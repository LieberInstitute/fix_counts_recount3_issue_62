"""The list of all the mouse samples of recount3 (sra.recount_project.MD.gz), which
available_projects() uses for the number of samples of each project, with the samples
of the metadata of each project. The published list:
* does not have the 38 samples that were missing from the count files
  (processed-data/gencode_latest/15_list_samples/added.tsv)
* has 56 runs of SRP150473 that are not in its metadata nor in its count files

The rows of these 29 projects are replaced by the ones of their own recount_project
files. All the other rows stay the same, in the same order.

Usage: srun -p katun --mem=4G python3 01_project_list.py
Writes processed-data/release/01_project_list: changes.tsv and release (not in git)"""
import gzip
import subprocess
import urllib.request
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
out = main / "processed-data/release/01_project_list"
base = "https://recount-opendata.s3.amazonaws.com/recount3/release/"
rel = "mouse/data_sources/sra/metadata/"


def rows(path):
    with urllib.request.urlopen(base + path) as r:
        return gzip.decompress(r.read()).decode().splitlines()


added = [x.split("\t") for x in (main / "processed-data/gencode_latest/15_list_samples/added.tsv").read_text().splitlines()]
projects = sorted({p for p, _ in added} | {"SRP150473"})
own = {}
old = rows(rel + "sra.recount_project.MD.gz")
for p in projects:
    x = rows(f"{rel}{p[-2:]}/{p}/sra.recount_project.{p}.MD.gz")
    assert x[0] == old[0], p
    own[p] = x[1:]
new, done = [old[0]], set()
col = old[0].split("\t").index("project")
for line in old[1:]:
    p = line.split("\t")[col]
    if p not in own:
        new.append(line)
    elif p not in done:
        new += own[p]
        done.add(p)
assert done == set(projects)

gone, come = set(old) - set(new), set(new) - set(old)
run = lambda x: (x.split("\t")[col], x.split("\t")[1])
assert {run(x) for x in come} == {tuple(x) for x in added}
assert len(gone) == 56 and {run(x)[0] for x in gone} == {"SRP150473"}
assert len(new) == len(set(new)) == len(old) + 38 - 56
assert [x for x in old if x not in gone] == [x for x in new if x not in come]
ids = [x.split("\t")[1] for x in new[1:]]
assert len(ids) == len(set(ids))

f = out / "release" / rel / "sra.recount_project.MD.gz"
f.parent.mkdir(parents=True, exist_ok=True)
with open(f, "wb") as fh, gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0) as gz:
    gz.write(("\n".join(new) + "\n").encode())
with open(out / "changes.tsv", "w") as fh:
    print("project", "run", "change", sep="\t", file=fh)
    for x, what in sorted([(y, "added") for y in come] + [(y, "removed") for y in gone]):
        print(*run(x), what, sep="\t", file=fh)
print(f"{len(old) - 1} samples in the published list, {len(new) - 1} in the new one")
