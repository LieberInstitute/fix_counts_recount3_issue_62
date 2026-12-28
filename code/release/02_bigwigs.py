"""The realigned BigWig files that have to replace public ones: compares each realigned
file (from = realigned in 15_list_samples/bigwigs.tsv.gz) with the public file on S3, by
size and checksum (ETag). Only reads the headers of the public files.

Usage: srun -p katun -c 16 --mem=8G python3 02_bigwigs.py
Writes processed-data/release/02_bigwigs/bigwigs.tsv: path in the release, organism,
project, run, realigned file, its bytes, bytes and ETag of the public file, and
same_as_public"""
import gzip
import os
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from glob import glob, escape
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
out = main / "processed-data/release/02_bigwigs"
out.mkdir(parents=True, exist_ok=True)
etag_py = str(main / "code/gencode_latest/s3_etag.py")


def one(row):
    org, src, p, r, where = row[:5]
    (f,) = glob(escape(where) + "/*sra.all.bw")
    path = f"{org}/data_sources/{src}/base_sums/{p[-2:]}/{p}/{r[-2:]}/{src}.base_sums.{p}_{r}.ALL.bw"
    req = urllib.request.Request("https://recount-opendata.s3.amazonaws.com/recount3/release/" + path, method="HEAD")
    with urllib.request.urlopen(req) as h:
        size, etag = int(h.headers["Content-Length"]), h.headers["ETag"].strip('"')
    mine = os.path.getsize(f)
    same = mine == size and subprocess.run([sys.executable, etag_py, f, etag], capture_output=True).returncode == 0
    return [path, org, p, r, os.path.relpath(f, main), mine, size, etag, same]


with gzip.open(main / "processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz", "rt") as fh:
    todo = [x for x in (line.rstrip("\n").split("\t") for line in fh) if x[5] == "realigned"]
with ThreadPoolExecutor(16) as ex:
    res = sorted(ex.map(one, todo))
with open(out / "bigwigs.tsv", "w") as fh:
    print("path", "organism", "project", "run", "file", "bytes", "public_bytes", "public_etag", "same_as_public", sep="\t", file=fh)
    for x in res:
        print(*x, sep="\t", file=fh)
for s in (True, False):
    x = [y for y in res if y[8] is s]
    print(f"{len(x)} files, {sum(y[5] for y in x) / 1e9:.2f} GB, same_as_public = {s}; {sum(y[5] == y[6] for y in x)} with the size of the public one")
