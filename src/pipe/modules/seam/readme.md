# seam: composite two warped panorama layers

this module normalises the overlap weights of two layers that both carry an
alpha footprint (as produced by the `pano` module). it is meant to replace
`blend` in a panorama chain: instead of painting the top layer over the back
one, both layers contribute according to their distance from their own image
border, so the seam sits where both have equal confidence.

in `soft` mode the weight is `a_top / (a_back + a_top)`. in `hard` mode the
larger of the two alphas wins, which produces a hard seam along the equal
distance line. `power` biases the soft transition.

## connectors

* `back` the accumulated panorama so far
* `input` the new warped layer
* `output` the composited layer. alpha is the union of both footprints

## parameters

* `mode` soft normalised weights or hard argmax seam
* `power` exponent applied to the soft weight. 1 is a linear transition
