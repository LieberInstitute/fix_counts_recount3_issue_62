"""Lists every public file of recount3/release on S3 (path, bytes, ETag and date). Only
lists the bucket, no file is downloaded.

Usage: srun -p katun -c 8 --mem=8G python3 03_list_public.py
Writes processed-data/final_checks/03_list_public/public.tsv.gz (not in git) and
summary.tsv: files and bytes of each organism, source and type"""
import gzip
import html
import re
import subprocess
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
out = main / "processed-data/final_checks/03_list_public"
out.mkdir(parents=True, exist_ok=True)
root = "recount3/release/"
find = re.compile("<Key>(.*?)</Key><LastModified>(.*?)</LastModified><ETag>(.*?)</ETag>.*?<Size>(\\d+)</Size>")


def ls(prefix, delimiter=""):
    files, folders, token = [], [], None
    while True:
        q = {"list-type": "2", "prefix": root + prefix}
        if delimiter:
            q["delimiter"] = delimiter
        if token:
            q["continuation-token"] = token
        for i in range(6):
            try:
                with urllib.request.urlopen("https://recount-opendata.s3.amazonaws.com/?" + urllib.parse.urlencode(q), timeout=60) as r:
                    x = r.read().decode()
                break
            except OSError:
                if i == 5:
                    raise
        y = find.findall(x)
        z = re.findall("<CommonPrefixes><Prefix>(.*?)</Prefix>", x)
        assert int(re.search("<KeyCount>(\\d+)<", x)[1]) == len(y) + len(z), prefix
        files += [(html.unescape(k)[len(root):], int(s), html.unescape(e).strip('"'), d[:10]) for k, d, e, s in y]
        folders += [html.unescape(k)[len(root):] for k in z]
        token = re.search("<NextContinuationToken>(.*?)<", x)
        if not token:
            return files, folders
        token = html.unescape(token[1])


# Go down 5 levels (organism/data_sources/source/type/last 2 digits), then list everything
files, level = [], [""]
with ThreadPoolExecutor(32) as ex:
    for depth in range(5):
        res = list(ex.map(lambda p: ls(p, "/"), level))
        files += [y for x in res for y in x[0]]
        level = [y for x in res for y in x[1]]
    files += [y for x in ex.map(ls, level) for y in x[0]]
files = sorted(set(files))
n = defaultdict(lambda: [0, 0])
with gzip.open(out / "public.tsv.gz", "wt") as fh:
    print("path", "bytes", "etag", "date", sep="\t", file=fh)
    for x in files:
        print(*x, sep="\t", file=fh)
        s = x[0].split("/")
        k = (s[0], s[2] if len(s) > 4 else "", s[3] if len(s) > 4 else "/".join(s[1:-1]))
        b = s[-1].split(".")
        a = ""
        if k[2] in ("gene_sums", "exon_sums") and len(b) > 2:
            a = b[-2]
        elif k[2] == "junctions" and len(b) > 3:
            a = ".".join(b[-3:-1])
        n[(*k, a)][0] += 1
        n[(*k, a)][1] += x[1]
with open(out / "summary.tsv", "w") as fh:
    print("organism", "source", "type", "annotation", "files", "GB", sep="\t", file=fh)
    for k, v in sorted(n.items()):
        print(*k, v[0], f"{v[1] / 1e9:.2f}", sep="\t", file=fh)
print(len(files), "files")
