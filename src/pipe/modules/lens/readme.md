# lens: apply or correct lens distortions

this module implements two models:

* `double sphere` follows
[The Double Sphere Camera Model Vladyslav Usenko, Nikolaus Demmel and Daniel Cremers](https://arxiv.org/pdf/1807.08957.pdf)
and is a good fit for fisheye and anamorphic lenses.
* `ptlens` is the radial polynomial used by panotools/hugin:
`r_out = r * (d + c r + b r^2 + a r^3)` with `d = 1-(a+b+c)`,
`r` normalised by half the smaller image dimension. per-channel
coefficients allow tca correction in the same pass.

## connectors

* `input` the input image
* `output` the output image after applying lens distortion

## parameters

* `model` choose the double sphere or the ptlens model
* `center` double sphere: move the center of the projection
* `scale` double sphere: scale the image larger or smaller
* `squish0` the radius of one of the spheres
* `squish1` the other radius used for the mapping
* `ca red` double sphere: some fake chromatic aberration correction, just scales the red image plane
* `ca blue` double sphere: some fake chromatic aberration correction, just scales the blue image plane
* `abc` ptlens radial distortion coefficients a,b,c
* `shift` ptlens distortion centre shift in full-resolution pixels
* `tca red` ptlens: extra red channel coefficients a,b,c,d. identity is 0,0,0,1
* `tca blue` ptlens: extra blue channel coefficients a,b,c,d. identity is 0,0,0,1
