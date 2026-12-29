"""The list of the LIBD samples of recount3 (LIBD.recount_project.MD.gz), which
available_projects() uses, with the 263 samples of DGGCL. All the files of this project
are public since July 2026, but it's missing from the published list, so recount3 users
can't find it. The other rows are the same.

Usage: srun -p katun --mem=2G python3 10_libd_project_list.py (before 03_build.py)
Writes processed-data/release/10_libd_project_list/release (not in git)"""
import gzip
import subprocess
import urllib.request
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
base = "https://recount-opendata.s3.amazonaws.com/recount3/release/"
rel = "human/data_sources/LIBD/metadata/"


def rows(path):
    with urllib.request.urlopen(base + path) as r:
        return gzip.decompress(r.read()).decode().splitlines()


old = rows(rel + "LIBD.recount_project.MD.gz")
new = rows(rel + "CL/DGGCL/LIBD.recount_project.DGGCL.MD.gz")
assert old[0] == new[0] and len(old) == 1204 and len(new) == 264
i = old[0].split("\t").index("rail_id")
ids = [x.split("\t")[i] for x in old[1:] + new[1:]]
assert not any("DGGCL" in x for x in old)
print(len(ids) - len(set(ids)), "repeated rail_ids")
f = main / "processed-data/release/10_libd_project_list/release" / rel / "LIBD.recount_project.MD.gz"
f.parent.mkdir(parents=True, exist_ok=True)
with gzip.open(f, "wt") as fh:
    fh.write("\n".join(old + new[1:]) + "\n")
print(len(old) - 1, "+", len(new) - 1, "samples")
