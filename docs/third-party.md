# Third-party components

The statistical implementation is MELDz, installed separately at the pinned
revision. R is not a runtime dependency.

`helpers/competitors/vendor` contains released PASSAGE line-finding/fitting code,
commit e88e95ba7181e6625db2bfb83944e412dca18d14. Its source listing, attribution and
MIT license are preserved. `cwt_inventory.py` restricts the released fit to the
same 15 emission lines as MELDz; the surrounding adapter supplies the same
one-dimensional measurements and omits information available to expert review.
The upstream fast-fit conventions are retained. This adaptation is separate
from the unmodified MELDz model API.

The template library contains the twelve Grizli FSPS-derived continua and four
emission-line complexes exported with fsps_templates=True, line_complexes=True,
fwhm=400. The arrays, names, normalizations and Grizli MIT license are included
in `helpers/competitors/assets`. The source is https://github.com/gbrammer/grizli.
Cite Grizli and the FSPS references given in the manuscript when using these
components. The fitting code solves nonnegative template amplitudes with signed
regional offsets and searches/refines the same initial redshift-width grid.

Optional integration dependencies are dynesty, particles, and Pigeons.jl with
PythonCall. Their own licenses and citations apply. Data-product acknowledgments
and data licenses are distinct from the software license.
