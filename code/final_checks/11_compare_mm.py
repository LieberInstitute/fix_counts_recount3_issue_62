"""Compares the public junction files of every human and mouse project (08_read_public.sh)
with recount_qc: the junctions and reads of each column of ALL.MM have to be those of
junction_count and junction_coverage of its sample (by the rail_id in ALL.ID), and all the
samples have to be there.

Files that the release replaces are not included.
Usage: srun -p katun -c 16 --mem=24G python3 11_compare_mm.py
Writes, in processed-data/final_checks/11_compare_mm: summary.tsv, files.tsv (files with
problems) and samples.tsv (samples with other totals or missing)"""
import csv
import gzip
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
D = P / "final_checks"
out = D / "11_compare_mm"
out.mkdir(parents=True, exist_ok=True)


def read(f):
    res = defaultdict(lambda: {"MM": {}, "ID": {}, "dim": None, "error": []})
    with gzip.open(f, "rt") as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            s = x[0].split("/")
            r, t = res[s[0], s[2], s[5]], x[0].split(".")[-2]
            if x[1] == "ERROR":
                r["error"].append(f"{t} {x[2]}")
            elif t == "ID":
                r["ID"][int(x[1])] = x[2]
            elif x[1] == "0":
                r["dim"] = [int(y) for y in x[2].split(" ")]
            else:
                r["MM"][int(x[1])] = (int(x[2]), int(x[3]))
    return {k: dict(v) for k, v in res.items()}


def qc(k):
    o, s, p = k
    f = P / f"gencode_latest/22_get_recount_qc/{o}/{s}.recount_qc.{p}.MD.gz"
    if not f.exists():
        f = D / f"11_get_recount_qc/{o}.{s}.recount_qc.{p}.MD.gz"
    if not f.exists():
        return k, None
    with gzip.open(f, "rt", newline="") as fh:
        return k, {x["rail_id"]: (x["external_id"], int(float(x["junction_count"] or 0)), int(float(x["junction_coverage"] or 0))) for x in csv.DictReader(fh, delimiter="\t")}


if __name__ == "__main__":
    data = defaultdict(lambda: {"MM": {}, "ID": {}, "dim": None, "error": []})
    n, bad_files, bad = Counter(), [], []
    with ProcessPoolExecutor(16) as ex:
        for res in ex.map(read, sorted((D / "08_read_public").glob("junctions.*.tsv.gz"))):
            for k, v in res.items():
                d = data[k]
                d["MM"].update(v["MM"])
                d["ID"].update(v["ID"])
                d["dim"] = v["dim"] or d["dim"]
                d["error"] += v["error"]
        for k, q in ex.map(qc, sorted(data), chunksize=50):
            d, o = data[k], k[:2]
            n[o, "projects"] += 1
            why = list(d["error"])
            if d["dim"] is None:
                why.append("no MM file")
            else:
                rows, cols, entries, found, wrong = d["dim"]
                if entries != found or wrong:
                    why.append(f"{found} of {entries} entries, {wrong} out of range")
                if cols != len(d["ID"]):
                    why.append(f"{cols} columns, {len(d['ID'])} samples in ID")
            if len(set(d["ID"].values())) != len(d["ID"]):
                why.append("repeated samples in ID")
            if q is None:
                why.append("no recount_qc")
            if why:
                bad_files.append((*k, "; ".join(why)))
                n[o, "projects with problems"] += 1
            if q is None or d["dim"] is None:
                continue
            for j, r in d["ID"].items():
                n[o, "samples"] += 1
                if r not in q:
                    bad.append((*k, r, "", "", "", *d["MM"].get(j, ("", "")), "not in recount_qc"))
                elif d["MM"].get(j) != q[r][1:]:
                    bad.append((*k, r, *q[r], *d["MM"].get(j, ("", "")), "other totals"))
                else:
                    n[o, "same totals"] += 1
            for r in set(q) - set(d["ID"].values()):
                bad.append((*k, r, *q[r], "", "", "missing, without junctions" if q[r][1] == 0 else "missing"))
    for x in bad:
        n[x[:2], x[-1]] += 1
    with open(out / "summary.tsv", "w") as fh:
        print("organism", "source", "result", "n", sep="\t", file=fh)
        for (o, r), v in sorted(n.items()):
            print(*o, r, v, sep="\t", file=fh)
    with open(out / "files.tsv", "w") as fh:
        print("organism", "source", "project", "problem", sep="\t", file=fh)
        for x in sorted(bad_files):
            print(*x, sep="\t", file=fh)
    with open(out / "samples.tsv", "w") as fh:
        print("organism", "source", "project", "rail_id", "sample", "junction_count", "junction_coverage", "mm_junctions", "mm_reads", "problem", sep="\t", file=fh)
        for x in sorted(bad, key=str):
            print(*x, sep="\t", file=fh)
    print(open(out / "summary.tsv").read())
