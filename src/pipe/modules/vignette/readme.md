# vignette: apply or remove vignetting

two models are available:

* `separable` is the original model: a separable double sigmoid of a
polynomial in x and y, with rotatable main axes.
* `radial polynomial` is the hugin/panotools model:
`vig = c0 + c1 q + c2 q^2 + c3 q^3` where `q = |d|^2` and `d` is the
distance from the centre normalised by the image corner radius.

## connectors

* `input`
* `output`

## parameters

* `center` the center of the vignette. (0,0) is the center of the image
* `coef0`  separable: coefficients of the attenuation (x^2 and x^4) along the first axis
* `coef1`  separable: coefficients of the attenuation (x^2 and x^4) along the second axis
* `angle`  separable: rotate the main axes of the vignette
* `model` choose the separable or the radial polynomial model
* `correct` radial: multiply the factor (apply vignette) or divide by it (correct vignette)
* `radial` radial: polynomial coefficients c0,c1,c2,c3
