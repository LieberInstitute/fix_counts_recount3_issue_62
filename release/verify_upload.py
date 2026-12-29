"""Compares a copy of the release with its manifest, after the upload.

Usage, in the release folder:

    python3 verify_upload.py s3
        Size of each file on S3, and its md5 sum if it was uploaded in one part. It only
        lists the bucket, which is public: it needs no credentials and downloads nothing.
    python3 verify_upload.py s3 --full
        The same, and the checksum of the files uploaded in parts, from the local copy.
        It reads nearly 1 TB, so run it as a job.
    python3 verify_upload.py <folder> [threads]
        md5 sum of each file in a folder with human/ and mouse/, such as the IDIES
        copy. Only needs manifest.tsv.gz next to this script. The files that are not in the
        folder are listed, but they are not an error, as IDIES does not have all the projects.

Writes verify.<s3 or folder>.tsv with the files that are missing or different, and ends with
an error if there are any."""
import csv
import gzip
import hashlib
import html
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

here = Path(__file__).resolve().parent
BUCKET = "https://recount-opendata.s3.amazonaws.com/"
ROOT = "recount3/release/"
MIB = 1024 * 1024
find = re.compile("<Key>(.*?)</Key>.*?<ETag>(.*?)</ETag>.*?<Size>(\\d+)</Size>", re.S)


def ls(prefix):
    """The files of S3 with a prefix: path, size and ETag"""
    res, token = [], None
    while True:
        q = {"list-type": "2", "prefix": ROOT + prefix}
        if token:
            q["continuation-token"] = token
        for i in range(6):
            try:
                with urllib.request.urlopen(BUCKET + "?" + urllib.parse.urlencode(q), timeout=60) as r:
                    x = r.read().decode()
                break
            except OSError:
                if i == 5:
                    raise
                time.sleep(2**i)
        y = find.findall(x)
        assert int(re.search("<KeyCount>(\\d+)<", x)[1]) == len(y), prefix
        res += [(html.unescape(k)[len(ROOT):], int(s), html.unescape(e).strip('"')) for k, e, s in y]
        token = re.search("<NextContinuationToken>(.*?)<", x)
        if not token:
            return res
        token = html.unescape(token[1])


def md5(f):
    h = hashlib.md5()
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(MIB), b""):
            h.update(chunk)
    return h.hexdigest()


def same_parts(f, etag):
    """ETag of a file uploaded in parts: the md5 of the md5 sums of its parts"""
    n, total = int(etag.split("-")[1]), f.stat().st_size
    for size in (s * MIB for s in (8, 16, 5, 10, 15, 32, 50, 64, 100, 128, 256, 512)):
        if -(-total // size) == n:
            parts = []
            with open(f, "rb") as fh:
                for chunk in iter(lambda: fh.read(size), b""):
                    parts.append(hashlib.md5(chunk).digest())
            if f"{hashlib.md5(b''.join(parts)).hexdigest()}-{n}" == etag:
                return True
    return False


with gzip.open(here / "manifest.tsv.gz", "rt", newline="") as fh:
    files = list(csv.DictReader(fh, delimiter="\t"))
where, full = sys.argv[1], "--full" in sys.argv


def in_s3(x):
    if x["path"] not in public:
        return "missing"
    size, etag = public[x["path"]]
    if size != int(x["bytes"]):
        return "other size"
    if "-" not in etag:
        return "same md5 sum" if etag == x["md5"] else "other contents"
    if full:
        return "same checksum of its parts" if same_parts(here / "files" / x["path"], etag) else "other contents"
    if etag == x["public_etag"]:
        return "not replaced"
    return "same size (uploaded in parts)"


def in_folder(x):
    f = Path(where) / x["path"]
    if not f.exists():
        return "not in this copy"
    if f.stat().st_size != int(x["bytes"]):
        return "other size"
    return "same md5 sum" if md5(f) == x["md5"] else "other contents"


if where == "s3":
    ## Folders with up to 3 levels, such as mouse/data_sources/sra/gene_sums/63/
    folders = sorted({"/".join(x["path"].split("/")[:5]) + "/" if x["path"].count("/") > 5 else x["path"] for x in files})
    with ThreadPoolExecutor(32) as ex:
        public = {k: (s, e) for y in ex.map(ls, folders) for k, s, e in y}
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(in_s3, files))
else:
    threads = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 4
    with ThreadPoolExecutor(threads) as ex:
        res = list(ex.map(in_folder, files))

good = ("same md5 sum", "same checksum of its parts", "same size (uploaded in parts)")
name = "s3" if where == "s3" else "folder"
bad = 0
with open(here / f"verify.{name}.tsv", "w") as fh:
    print("path", "change", "result", sep="\t", file=fh)
    for x, r in zip(files, res):
        if r not in good:
            bad += r != "not in this copy"
            print(x["path"], x["change"], r, sep="\t", file=fh)
for (a, r), n in sorted(Counter((x["action"], r) for x, r in zip(files, res)).items()):
    print(n, "corrected" if a == "replace" else "new", "files:", r)
print(f"{len(files)} files in the manifest, {bad} with problems")
sys.exit(bad > 0)
