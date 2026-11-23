"""Read the study's fixed raw-file manifest using the published PASSAGE windows."""

from pathlib import Path
import meldz
from .common import cohort, sha, write_json


def prepare(raw_directory, output, objects=None):
    raw_directory, output = Path(raw_directory), Path(output)
    manifest = cohort()
    if objects is not None:
        manifest = manifest[manifest.object_id.isin(objects)]
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    for row in manifest.itertuples():
        path = raw_directory / row.spectrum_filename
        if sha(path) != row.fits_sha256:
            raise ValueError(f"Raw FITS checksum differs: {path}")
        data = meldz.read_grizli_spec1d(path, object_id=row.object_id)
        target = output / (row.object_id + ".csv")
        data.to_csv(target, index=False)
        rows.append(
            {
                "object_id": row.object_id,
                "raw_sha256": row.fits_sha256,
                "prepared_sha256": sha(target),
                "n_measurements": len(data),
            }
        )
    write_json(
        output / "preparation.json",
        {
            "objects": rows,
            "n_objects": len(rows),
            "flux": "Grizli flux minus contamination, multiplied by 1e20",
            "windows_um": meldz.PASSAGE_PAR028_FILTER_INTERVALS_UM,
        },
    )
