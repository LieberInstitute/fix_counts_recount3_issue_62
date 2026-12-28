"""The size and checksum (ETag) of the public files, on S3, of the folders that the
release has files in. Only lists the bucket: no file is downloaded.

Usage: srun -p katun -c 8 --mem=4G python3 05_public_files.py, after 03_build.py
Writes processed-data/release/05_public_files/public.tsv.gz (not in git): path, bytes,
ETag and date"""
import gzip
import html
import re
import subprocess
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
out = main / "processed-data/release/05_public_files"
out.mkdir(parents=True, exist_ok=True)
root = "recount3/release/"
find = re.compile("<Key>(.*?)</Key><LastModified>(.*?)</LastModified><ETag>(.*?)</ETag>.*?<Size>(\\d+)</Size>")


def ls(prefix):
    res, token = [], None
    while True:
        q = {"list-type": "2", "prefix": root + prefix}
        if token:
            q["continuation-token"] = token
        for i in range(5):
            try:
                with urllib.request.urlopen("https://recount-opendata.s3.amazonaws.com/?" + urllib.parse.urlencode(q), timeout=60) as r:
                    x = r.read().decode()
                break
            except OSError:
                if i == 4:
                    raise
        n = int(re.search("<KeyCount>(\\d+)<", x)[1])
        y = find.findall(x)
        assert n == len(y), prefix
        res += [(html.unescape(k)[len(root):], int(s), html.unescape(e).strip('"'), d[:10]) for k, d, e, s in y]
        token = re.search("<NextContinuationToken>(.*?)<", x)
        if not token:
            return res
        token = html.unescape(token[1])


with open(main / "processed-data/release/03_build/files.tsv") as fh:
    paths = [x.split("\t")[0] for x in fh][1:]
prefixes = set()
for x in paths:
    s = x.split("/")
    # base_sums: the folder of the sample
    n = 7 if "/base_sums/" in x else 5
    prefixes.add("/".join(s[:min(n, len(s) - 1)]) + "/" if len(s) > 5 else "/".join(s))
with ThreadPoolExecutor(16) as ex:
    res = sorted({y for x in ex.map(ls, sorted(prefixes)) for y in x})
with gzip.open(out / "public.tsv.gz", "wt") as fh:
    print("path", "bytes", "etag", "date", sep="\t", file=fh)
    for x in res:
        print(*x, sep="\t", file=fh)
print(len(prefixes), "folders,", len(res), "public files")
