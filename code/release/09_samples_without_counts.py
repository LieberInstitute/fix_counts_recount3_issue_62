"""Lists the recount3 samples that are not in the new gene and exon count files (GENCODE
v50, RefSeq R202611 and GENCODE M25), since they have no BigWig files.

Usage: srun -p katun --mem=8G python3 09_samples_without_counts.py
Writes release/samples_without_new_counts.tsv.gz: organism, source, project, external_id"""
import csv
import gzip
import subprocess
from collections import Counter
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
G = main / "processed-data/gencode_latest"


def rows(f):
    with gzip.open(f, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


have = set()
n = 0
for x in rows(G / "15_list_samples/bigwigs.tsv.gz"):
    n += 1
    have |= {(x["organism"], x["project"], x["run"]), (x["organism"], x["project"], x["sample"])}
## 56 runs of SRP150473 are only in the old list of mouse samples
listed = {(x["project"], x["external_id"]) for x in rows(main / "release/files/mouse/data_sources/sra/metadata/sra.recount_project.MD.gz")}
## The samples of the SRA, GTEx and TCGA projects, and those that had no files at JHPCE
samples = {(x["organism"], x["source"], x["project"], x["run"]) for x in rows(G / "02_bigwig_summary/samples.tsv.gz")}
with open(G / "04_list_missing_urls/wanted.tsv", newline="") as fh:
    samples |= {(x["organism"], x["source"], x["project"], x["run"]) for x in csv.DictReader(fh, delimiter="\t", fieldnames=["organism", "source", "project", "run"])}
samples = {x for x in samples if x[0] != "mouse" or x[2:] in listed}
total = Counter(x[0] for x in samples)
res = [x for x in samples if (x[0], *x[2:]) not in have]
assert n == 778553 and len(res) == 12145, (n, len(res), total)
with gzip.open(main / "release/samples_without_new_counts.tsv.gz", "wt") as fh:
    print("organism", "source", "project", "external_id", sep="\t", file=fh)
    for x in sorted(res):
        print(*x, sep="\t", file=fh)
print(n, "samples with new counts,", len(res), "without:")
projects = {x[:3] for x in res}
for k, v in sorted(Counter(x[:2] for x in res).items()):
    print("  ", *k, v, "samples of", sum(p[:2] == k for p in projects), "projects")
