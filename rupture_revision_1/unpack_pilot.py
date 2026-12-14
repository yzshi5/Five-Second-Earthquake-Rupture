"""Extract just the two sets of curves and one catalog table from verified pilot archives."""
import argparse
from pathlib import Path
import shutil
import tarfile
import zipfile

from prepare import PILOT_CSV_SHA256, filehash

SCARDEC = "595bf8471dfa5ac7386e62447690e4709c403ca90f878c587adb51cd087f0a5c"
ZENODO = "2332f03311cc0cb6c06e0bad4a4d0bf63932b5c506fc65b1f882ca76ab7ad926"
CSV = "multiscale_structural_transition_framework_v1.0.0/data/gcmt_1976_2024.csv"


def unpack(stf, archive, out):
    for path, expected in ((stf,SCARDEC), (archive,ZENODO)):
        if filehash(path) != expected:
            raise ValueError(f"{path.name} differs from the published pilot input. Check its version.")
    root = out/"SCARDEC"
    root.mkdir(parents=True, exist_ok=False)
    count = 0
    with tarfile.open(stf, mode="r|bz2") as tar:
        for member in tar:
            name = Path(member.name).name
            if not member.isfile() or not name.startswith(("fctmoysource_", "fctoptsource_")):
                continue
            with tar.extractfile(member) as src, (root/name).open("xb") as dst:
                shutil.copyfileobj(src,dst)
            count += 1
    if count != 8728:
        raise ValueError(f"Expected 8728 source curves, got {count}")
    table = out/Path(CSV).name
    with zipfile.ZipFile(archive) as z, z.open(CSV) as src, table.open("xb") as dst:
        shutil.copyfileobj(src,dst)
    if filehash(table) != PILOT_CSV_SHA256:
        raise ValueError("Extracted catalog checksum mismatch")
    print("Verified both archives and extracted 8,728 curves and the GCMT table.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("scardec_tar_bz2", "zenodo_zip", "output_folder"):
        p.add_argument(key,type=Path)
    a = p.parse_args()
    unpack(a.scardec_tar_bz2,a.zenodo_zip,a.output_folder)
