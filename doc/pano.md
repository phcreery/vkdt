# panorama stitching in vkdt: porting hugin's pano warp

Status: design/roadmap. `pano` module v0 is implemented alongside this file
(`src/pipe/modules/pano`). Remaining work is listed at the end.

## verdict

Feasible. The warp itself is the easy part: hugin already contains a GPU
reference implementation. `PanoToolsTransformGPU.cpp::Transform::emitGLSL()`
emits GLSL for the entire libpano transform stack, including fisheye, thoby,
equisolid, orthographic, mercator, translation and the plane-transfer model.
The photometric pass is emitted by `photometric/ResponseTransform.h::emitGLSL`.
`nona -g` has used that OpenGL path for years.

What is actually hard:

* vkdt graph plumbing: per-image parameters, an output that is not the same
  size as the input, and memory for N full-size pano buffers.
* blending quality: hugin's GUI path uses external enblend (multiband); vkdt
  has `blend` and feathering but no enblend equivalent.
* alignment: hugin's `cpfind` + `autooptimiser` produce the `.pto`; no vkdt
  equivalent. Start by importing existing `.pto` files.

## what hugin does

Per output pixel, one inverse chain:

```
pano pixel -> pano projection -> equirect -> rotate (yaw) -> sphere
           -> rotate (pitch, roll) -> source projection
           -> radial distortion -> centre shift -> source pixel
```

Then interpolate, emit an alpha/valid mask, and blend.

| concern | hugin code |
|---|---|
| transform stack | `panotools/PanoToolsInterface.cpp` (`updatePTData`, `SetMakeParams`) |
| projection mapping | `panotools/PanoToolsInterface.cpp` (`setFullImage`) |
| readable reference math | `nona/SpaceTransform.cpp` (`Init`, `InitInv`) |
| GLSL emitter (portable) | `panotools/PanoToolsTransformGPU.cpp:461` |
| remap loop + alpha | `vigra_ext/ImageTransforms.h:102`, `nona/RemappedPanoImage.h` |
| photometric GLSL | `photometric/ResponseTransform.h:583` |

Conventions that must be copied exactly:

* pixel centres: `p = ipos + 0.5 - W/2`; a source offset `q` becomes
  `uv = q/W + 0.5`.
* pano distance:
  `rectilinear: d = W/(2 tan(hfov/2))`; every other projection `d = W/hfov`.
  Same rule for the source image with its own width and hfov.
* radial model (ptlens a,b,c), after the source projection, in source pixels:
  `r = |q| / (0.5 min(W,H))`,
  `q *= 1-(a+b+c) + c r + b r^2 + a r^3`.
  This direction is a direct polynomial evaluation, no Newton iteration.
* rotation: yaw is an equirect longitude shift (`rotate_erect`); pitch/roll use
  `M = Rx(-pitch) * Rz(-roll)` (`SpaceTransform.cpp` `SetMatrix`,
  `Matrix3.cpp`). `TransformVector` is `M^T v`.
* translation (`TrX/Y/Z`, `Tpy/Tpp`) is the one non-invertible piece
  (`plane_transfer_to_camera`). Deferred; `nona` also discards such pixels.
  `nona` itself only feathers/alpha-blends; the GUI path calls enblend.

## proposed vkdt graph

One `pano` instance per source image, then a chain of existing `blend`
modules. Each `pano` writes a full pano-size RGBA f16 buffer: RGB = warped
image, A = feather weight (0 outside). `blend` mode 0 already does
`mix(back, top.rgb, top.a * opacity)`.

```
i-raw:01 -> denoise -> demosaic -> colour/exposure -> pano:01 --\
i-raw:02 -> denoise -> demosaic -> colour/exposure -> pano:02 ---> blend:01 -> blend:02 -> o-exr
i-raw:03 -> denoise -> demosaic -> colour/exposure -> pano:03 -------------------/
```

vkdt facts this relies on:

* multiple sources are normal; each `i-raw:NN` has its own chain and filename.
* buffers are freed after their last reader
  (`pipe/graph-run-nodes-allocate.h`), so N pano buffers do not all need to be
  resident; peak is about 2-3.
* shader-only modules always have output ROI = input ROI
  (`pipe/graph-run-modules.h` default `create_nodes`). A module that changes
  the buffer size needs a DSO with `modify_roi_out` (as `resize` and `crop`
  do). `pano` therefore is a DSO + one compute shader.
* `commit_params` can precompute the rotation matrix and pack derived constants
  into std140 uniforms; `crop/main.c` is the template.

## modules to add / change

| module | action | why |
|---|---|---|
| `pano` | new (DSO + `main.comp`) | per-image warp: projections, yaw/pitch/roll, radial, tca, feather |
| `blend` | reuse | feather compositing |
| `exposure`, `colour` | reuse | `.pto` `Eev`, `Ra/Rb`, camera matrix |
| `vignette` | done | added hugin's radial `c0 + c1 r^2 + c2 r^4 + c3 r^6` model next to the separable one |
| `lens` | done | ptlens a,b,c + centre shift + per-channel tca, next to the double sphere model |
| `pano-align` | optional | spherical yaw/pitch/roll estimation; planar `align`/`algnsurf` are not a substitute |
| `vkdt-pto` tool | new CLI | parse `.pto` -> `.cfg` + per-`pano` params; hugin compatibility lives here |

## one module or several?

Several. One `pano` instance per image is the vkdt-idiomatic split: params per
instance, per-image preview, no fixed input limit, reuse of `blend`. A single
`stitch` module with N inputs (like `hdrmerge` with six) is the memory-optimal
alternative, but it forces fixed connector counts and collapses per-image
exposure/WB/denoise chains into kernel parameter arrays. Keep it as a later
optimization only.

Alignment and blend quality must stay outside the warp module.

## lensfun?

Not needed for the pano port.

* hugin does not use lensfun. Its DB is its own SQLite file `camlens.db`
  (`lensdb/LensDB.cpp`), and the `.pto` already carries explicit `a,b,c`,
  centre shift, TCA and vignetting values.
* vkdt's `lens` module is double-sphere and cannot express the ptlens model.
* A lensfun lookup is a data source, not a correction stage. If wanted, add a
  `string` parameter (`lens name` / `auto`) translated in `commit_params`
  inside `lens`/`pano`, optionally linking liblensfun. vkdt currently does not
  carry a lens model in EXIF metadata, so that would need adding too.

## gotchas

* circular vs full-frame fisheye scale (`_fisheye_circ` vs `_fisheye_ff`) must
  be validated against `nona`.
* wrap source U for equirectangular sources; write alpha=0 / rgb=0 for invalid
  pixels so `blend` keeps the back buffer.
* feather quality: start with source-border distance; enblend-class multiband
  is a later pass.
* vkdt ROI is scale-only (no x/y offset), so each warped buffer is full pano
  size. At 8k x 4k RGBA f16 that is ~256 MB per buffer; acceptable with
  last-ref freeing.
* GLSL float precision is fine for the polynomial and rotations; guard
  `atan(0,0)`, pole divisions, and rectilinear `tan` at 90 degrees.
* output colour: vkdt's chain is linear (camera -> Rec2020); set `colenc` for
  export.

## roadmap

1. `pano` v0: equirect destination, rectilinear source, yaw/pitch/roll,
   a,b,c, centre shift, feather alpha -- done.
2. add the remaining destination projections and fisheye/thoby/equisolid
   source projections from `PanoToolsTransformGPU.cpp`.
3. `vkdt-pto` importer and a multi-image `.cfg` generator.
4. `.pto` photometric mapping: `Eev` -> `exposure`, `Ra/Rb` -> `colour`,
   and the `V*`/`Ra`/`Rb` coefficients -> `vignette` and `pano`.
5. blending: seam-aware feather weights, optional multiband pass.
6. `pano-align`: control point / rotation estimation.

single image reprojection (fisheye -> equirect, etc.) is available as the
`pano` preset in `bin/presets/pano.pst`; multi-image stitching still needs a
generated `.cfg` because a preset cannot add other input files.

Verification: render the same `.pto` with `nona` and `vkdt-cli`, compare
warped layers and the final panorama as float EXR/PFM (pixel diff, corner
correspondences). The hugin GLSL emitter is the ground truth for formulas.
