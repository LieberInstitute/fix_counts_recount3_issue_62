"""Lists the public files to compare with the per-run files (junction totals, all the
human annotations, and the projects added after 2020), with their sizes, from the list
of 03_list_public.py.

Sets:
* junctions: ALL.MM and ALL.ID of every human and mouse project
* genes: the human gene files of G029, F006 and R109, and the ERCC and SIRV gene and exon
  files of human and mouse
* newer: the G026 or M023 gene and exon files of the projects without per-run files at
  JHPCE (added after 2020; LIBD, ega, ANSWER_ALS and TARGET_ALS)
* exons: the human exon files of G026, G029, F006 and R109 of 20 random SRA projects of
  each of the 10 tranches of 2020 (the last digit of the project)

Files that the release replaces are not listed: their new versions are checked.
Usage: srun -p katun --mem=8G python3 04_list_files.py
Writes processed-data/final_checks/04_list_files/<set>.tsv (path, bytes, ETag)"""
import csv
import gzip
import random
import subprocess
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
out = P / "final_checks/04_list_files"
out.mkdir(parents=True, exist_ok=True)
with gzip.open(main / "release/manifest.tsv.gz", "rt", newline="") as fh:
    release = {x["path"] for x in csv.DictReader(fh, delimiter="\t")}
per_run = set()
with gzip.open(P / "gencode_latest/15_list_samples/bigwigs.tsv.gz", "rt", newline="") as fh:
    for x in csv.DictReader(fh, delimiter="\t"):
        if x["from"] != "download":
            per_run.add((x["organism"], x["project"]))
sets = {k: [] for k in ("junctions", "genes", "newer", "exons")}
exons = {}
with gzip.open(P / "final_checks/03_list_public/public.tsv.gz", "rt", newline="") as fh:
    for x in csv.DictReader(fh, delimiter="\t"):
        s = x["path"].split("/")
        if len(s) != 7 or s[0] not in ("human", "mouse") or s[1] != "data_sources" or s[2] == "sra_ascot" or x["path"] in release:
            continue
        o, source, kind, p, f = s[0], s[2], s[3], s[5], s[6]
        a = f.split(".")[-2]
        y = (x["path"], int(x["bytes"]), x["etag"])
        if kind == "junctions" and f.startswith(f"{source}.junctions.{p}.ALL.") and a in ("MM", "ID"):
            sets["junctions"].append(y)
        elif kind in ("gene_sums", "exon_sums") and f == f"{source}.{kind}.{p}.{a}.gz":
            if (o, p) not in per_run:
                if a in ("G026", "M023"):
                    sets["newer"].append(y)
            elif a in ("ERCC", "SIRV") or (kind == "gene_sums" and a in ("G029", "F006", "R109")):
                sets["genes"].append(y)
            elif o == "human" and source == "sra" and kind == "exon_sums":
                exons.setdefault(p[-1], {}).setdefault(p, []).append(y)
random.seed(20261228)
for t in sorted(exons):
    for p in sorted(random.sample(sorted(exons[t]), 20)):
        sets["exons"] += exons[t][p]
for k, v in sets.items():
    with open(out / f"{k}.tsv", "w") as fh:
        for x in sorted(v):
            print(*x, sep="\t", file=fh)
    print(k, len(v), "files", f"{sum(x[1] for x in v) / 1e9:.1f} GB")
