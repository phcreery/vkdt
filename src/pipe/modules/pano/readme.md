# pano: warp an image into a panorama projection

this is the per-image warp for panorama stitching. it maps the output
panorama pixels backwards into the source image and writes rgba, where the
alpha channel is a feather weight that `blend` can use directly
(mode `over`, mask off).

the math follows hugin's libpano stack: output projection -> equirect ->
yaw -> sphere -> pitch/roll -> source projection -> radial distortion ->
centre shift. see `doc/pano.md` for the overall plan and remaining work.

the shipped `pano` preset (`ctrl-p` in darkroom) inserts a single-image
reprojection into the default graph. it assumes pano comes after crop and
before colour.

use one `pano` instance per source image and chain `seam` instances to
composite them (`blend` also works, but `seam` normalises the overlap
weights instead of painting the top layer over the back one). set `width`/`height` on every instance to the same panorama
size. a `.pto` importer is planned; until then set the parameters by hand.

not yet implemented: translation (`TrX/Y/Z`), vignetting (apply the
`vignette` module before `pano`), and stitching/seam optimisation.

## parameters

* `srcproj` projection of the source image: rectilinear, cylindrical, circular fisheye, full frame fisheye, equirectangular, stereographic, mercator, transverse mercator, sinusoidal
* `destproj` projection of the panorama. same list. equirectangular is the usual choice
* `hfov` horizontal field of view of the source image in degrees, as stored in the pto `v` parameter
* `desthfov` horizontal field of view of the panorama in degrees (360 for a full equirect)
* `yaw` yaw of the source image in degrees
* `pitch` pitch of the source image in degrees
* `roll` roll of the source image in degrees
* `abc` ptlens radial distortion coefficients a,b,c of the source image
* `tca red` extra radial coefficients a,b,c,d for the red channel. identity is 0,0,0,1
* `tca blue` extra radial coefficients a,b,c,d for the blue channel. identity is 0,0,0,1
* `shift` lens centre shift d,e in full-resolution source pixels
* `feather` width of the alpha feather in pixels. 0 disables it
* `width` output panorama width in pixels. 0 uses the input width
* `height` output panorama height in pixels. 0 uses the input height

## connectors

* `input` the source image, ideally after demosaic and colour
* `output` the warped panorama-sized image. rgb is the warped image, alpha is the feather weight
