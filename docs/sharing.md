# Before making this repository public

No observed PASSAGE spectra or per-spectrum fitted outputs are included in the
source files. `inputs/`, `results/` and source archives in `dist/` are ignored.
Push the tracked repository, rather than uploading a ZIP of the entire local
folder. Code that generates or reads observations is not itself an observation.

Review these bundled materials with the relevant data owners/collaborators:

- `data/cohort.csv`: the 3,392 object IDs, spectrum filenames, raw-file checksums,
  selection labels, quality flags and reference redshifts.
- `data/simulation_sources.csv` and `data/timing_panel.csv`: subsets of object IDs.
- `data/visual_assessments.csv`: five object-specific human inspection judgments.
- `helpers/competitors/assets/library.npz`: Grizli/FSPS model-template arrays,
  not observed PASSAGE spectra. Review template redistribution terms separately
  from the Grizli software license.

The released PASSAGE code and its attribution/license are retained under
`helpers/competitors/vendor`. Data/template rights are distinct from the
repository's software license. No redistribution permission has been inferred
from the availability of a software license.

The earlier, separate MELDz package source archive contained observed-data
validation fixtures. That archive is not included in this repository. Review the
package separately before publishing its fixtures or its complete source ZIP.
