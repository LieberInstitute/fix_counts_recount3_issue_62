"""Compares the size of every public BigWig file with the one of its copy at JHPCE, which
is the file whose total coverage was compared with recount_qc
(code/gencode_latest/23_compare_all_auc). A file cut short while it was uploaded would
have another size. The public files that the release replaces are not compared.

Usage: srun -p katun --mem=16G python3 12_bigwig_sizes.py, after 12_zst_sizes.sh
Writes, in processed-data/final_checks/12_bigwig_sizes: summary.tsv and different.tsv"""
import csv
import gzip
import os
import subprocess
from collections import Counter
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
out = P / "final_checks/12_bigwig_sizes"
out.mkdir(parents=True, exist_ok=True)


def rows(f):
    with gzip.open(f, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


release = {x["path"] for x in rows(main / "release/manifest.tsv.gz") if x["path"].endswith(".bw")}
with gzip.open(out / "zst_sizes.tsv.gz", "rt") as fh:
    zst = dict(x.rstrip("\n").split("\t") for x in fh)
size = {}
for x in rows(P / "gencode_latest/02_bigwig_summary/samples.tsv.gz"):
    # The .zst files: their decompressed size (12_zst_sizes.sh)
    v = ("bw", zst[x["dir"]]) if x["all_bw_file"] == "zst" else (x["all_bw_file"], x["all_bw_bytes"])
    size[x["organism"], x["project"], x["run"], x["dir"]] = v
local = {}
for x in rows(P / "gencode_latest/15_list_samples/bigwigs.tsv.gz"):
    if x["from"] == "download":
        v = ("bw", str(os.path.getsize(x["where"])))
    else:
        v = size.get((x["organism"], x["project"], x["run"], x["where"]), ("other folder", ""))
    local[x["organism"], x["source"], f"{x['project']}_{x['sample']}"] = (x["from"], *v)
n, bad, seen = Counter(), [], set()
for x in rows(P / "final_checks/03_list_public/public.tsv.gz"):
    s = x["path"].split("/")
    if len(s) < 5 or s[3] != "base_sums" or not s[-1].endswith(".ALL.bw") or s[0] not in ("human", "mouse"):
        continue
    k = (s[0], s[2], s[-1][len(f"{s[2]}.base_sums."):-len(".ALL.bw")])
    seen.add(k)
    o = k[:2]
    if k not in local:
        r = "not in the list of samples"
    elif x["path"] in release:
        r = "replaced by the release"
    else:
        w, kind, b = local[k]
        r = f"{w}: " + ("not compared, " + kind if kind != "bw" or not b else "same size" if b == x["bytes"] else "other size")
        if r.endswith("other size"):
            bad.append((*k, b, x["bytes"], x["path"]))
    n[o, r] += 1
for k in set(local) - seen:
    n[k[:2], "not public"] += 1
with open(out / "summary.tsv", "w") as fh:
    print("organism", "source", "result", "BigWig_files", sep="\t", file=fh)
    for (o, r), v in sorted(n.items()):
        print(*o, r, v, sep="\t", file=fh)
with open(out / "different.tsv", "w") as fh:
    print("organism", "source", "project_sample", "bytes_at_JHPCE", "public_bytes", "path", sep="\t", file=fh)
    for x in sorted(bad):
        print(*x, sep="\t", file=fh)
print(open(out / "summary.tsv").read())
