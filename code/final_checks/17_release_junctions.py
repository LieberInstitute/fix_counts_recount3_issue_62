"""The check of 11_compare_mm.py, for the junction files of the release: the junctions and
reads of each column of ALL.MM have to be those of junction_count and junction_coverage of
its sample in recount_qc, and all the samples with junctions have to be there. Uses the
recount_qc files of the release, or the public ones of the projects without a new one.

Usage: sbatch 17_release_junctions.sh, after code/release/03_build.py
Writes processed-data/final_checks/17_release_junctions: projects.tsv and samples.tsv
(samples with other totals, or missing)"""
import csv
import gzip
import os
import subprocess
import tempfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
F = main / "release/files"
S3 = "https://recount-opendata.s3.amazonaws.com/recount3/release/"
out = P / "final_checks/17_release_junctions"
out.mkdir(parents=True, exist_ok=True)
exe = tempfile.mkdtemp(dir=out) + "/fingerprint"
subprocess.run(["gcc", "-O2", "-o", exe, "fingerprint.c"], check=True)


def one(mm):
    s = mm.relative_to(F).parts
    o, source, p = s[0], s[2], s[5]
    z = subprocess.Popen(["zcat", str(mm)], stdout=subprocess.PIPE)
    x = subprocess.run([exe, "junctions"], stdin=z.stdout, capture_output=True, text=True, check=True).stdout.splitlines()
    assert z.wait() == 0
    rows, cols, entries, found, wrong = map(int, x[0].split("\t")[1:])
    total = [tuple(map(int, y.split("\t"))) for y in x[1:]]
    ## The ID files of the 3 LIBD projects did not change, so they are the public ones
    f = Path(str(mm).replace(".ALL.MM.gz", ".ALL.ID.gz"))
    z = f.read_bytes() if f.exists() else urllib.request.urlopen(S3 + str(f.relative_to(F))).read()
    ids = gzip.decompress(z).decode().split("\n")[1:]
    ids = [y for y in ids if y]
    files = [F / f"{o}/data_sources/{source}/metadata/{s[4]}/{p}/{source}.recount_qc.{p}.MD.gz",
             P / f"gencode_latest/22_get_recount_qc/{o}/{source}.recount_qc.{p}.MD.gz"]
    f = next(y for y in files if y.exists())
    with gzip.open(f, "rt", newline="") as fh:
        q = {y["rail_id"]: (y["external_id"], int(float(y["junction_count"] or 0)), int(float(y["junction_coverage"] or 0))) for y in csv.DictReader(fh, delimiter="\t")}
    bad = [] if entries == found and wrong == 0 and cols == len(ids) == len(set(ids)) == len(total) else [(o, source, p, "", "file", rows, cols, entries, found, wrong)]
    same = 0
    for r, t in zip(ids, total):
        if r in q and q[r][1:] == t:
            same += 1
        else:
            bad.append((o, source, p, r, "other totals", *q.get(r, ("", "", "")), *t))
    lack = [(o, source, p, r, "without junctions" if q[r][1] == 0 else "missing", *q[r], "", "") for r in set(q) - set(ids)]
    return (o, source, p, "release" if f == files[0] else "public", len(q), len(ids), same, len(lack)), bad + lack


todo = sorted(F.glob("*/data_sources/*/junctions/*/*/*.ALL.MM.gz"), key=lambda f: -f.stat().st_size)
with ThreadPoolExecutor(8) as ex:
    res = sorted(ex.map(one, todo))
os.remove(exe)
os.rmdir(os.path.dirname(exe))
with open(out / "projects.tsv", "w") as fh:
    print("organism", "source", "project", "recount_qc", "samples", "samples_in_junctions", "same_totals", "not_in_junctions", sep="\t", file=fh)
    for x, _ in res:
        print(*x, sep="\t", file=fh)
with open(out / "samples.tsv", "w") as fh:
    print("organism", "source", "project", "rail_id", "problem", "sample", "junction_count", "junction_coverage", "mm_junctions", "mm_reads", sep="\t", file=fh)
    for _, b in res:
        for x in sorted(b):
            print(*x, sep="\t", file=fh)
print(len(res), "projects,", sum(x[4] for x, _ in res), "samples:", sum(x[6] for x, _ in res), "with the same totals")
n = {}
for _, b in res:
    for x in b:
        n[x[4]] = n.get(x[4], 0) + 1
print(n)
