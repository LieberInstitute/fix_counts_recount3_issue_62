"""List of the mouse samples for the copy of recount3 at IDIES.

The list of the release has all the mouse projects of S3, with 28 projects (1,107 samples)
added to recount3 after its original release. IDIES has no files for them, so recount3
would list projects that can't be loaded from there. This list is the same without them:
the 10,088 mouse projects that IDIES has, with the corrected samples.

It has to replace mouse/data_sources/sra/metadata/sra.recount_project.MD.gz at IDIES only.

Usage, from the main folder of this repository, with the public list of the release and the
two tables of files of recount3-docs/docs:
    python3 code/release/14_idies_mouse_list.py <sra.recount_project.MD.gz> <recount3-docs/docs>"""
import csv
import gzip
import hashlib
import sys
from pathlib import Path

name = "sra.recount_project.MD.gz"
public, docs = Path(sys.argv[1]), Path(sys.argv[2])
with gzip.open("release/manifest.tsv.gz", "rt", newline="") as fh:
    md5 = [x["md5"] for x in csv.DictReader(fh, delimiter="\t") if x["path"] == f"mouse/data_sources/sra/metadata/{name}"]
assert [hashlib.md5(public.read_bytes()).hexdigest()] == md5, "not the list of the release"

## The projects added later don't have the recount_seq_qc table
with open(docs / "recount3_raw_project_files_with_default_annotation.csv") as a, open(docs / "recount3_metadata_files.csv") as b:
    later = {x["project"] for x, y in zip(csv.DictReader(a), csv.DictReader(b)) if x["organism"] == "mouse" and y["recount_seq_qc"] == "NA"}
assert len(later) == 28

with gzip.open(public, "rt", newline="") as fh:
    lines = fh.readlines()
i = lines[0].rstrip("\n").split("\t").index("project")
keep = [x for x in lines[1:] if x.split("\t")[i] not in later]
projects = {x.split("\t")[i] for x in keep}
assert len(projects) == 10088

out = Path("release/idies_mouse_list")
out.mkdir(exist_ok=True)
with open(out / name, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as fh:
    fh.write("".join([lines[0]] + keep).encode())
print(len(lines) - 1, "samples in the list of the release")
print(len(keep), "samples of", len(projects), "projects in the list for IDIES")
print("md5sum:", hashlib.md5((out / name).read_bytes()).hexdigest(), "size:", (out / name).stat().st_size)
