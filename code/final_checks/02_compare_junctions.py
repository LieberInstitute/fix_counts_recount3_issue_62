"""Compares the STAR junction files (01_scan_sjout.sh) with the published recount_qc
files, for every sample with files at JHPCE.

* The number of junctions and their reads have to be those of junction_count and
  junction_coverage.
* A junction file that was cut short has: malformed or unordered lines, reads with
  junctions in later chromosomes in the bamcount file, or a small share of the splices
  that STAR counted (star.number_of_splices:_total), in its unique reads.

Usage: srun -p katun -c 16 --mem=24G python3 02_compare_junctions.py
Writes, in processed-data/final_checks/02_compare_junctions: summary.tsv and
flagged.tsv, with every sample that is different"""
import csv
import gzip
import statistics
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
out = P / "final_checks/02_compare_junctions"
out.mkdir(parents=True, exist_ok=True)
COLS = ["organism", "source", "project", "sample", "status", "lines", "malformed", "unordered", "junctions", "unique", "multi", "last", "main_after", "other_after"]
SPL = "star.number_of_splices:_total"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def qc(k):
    o, s, p = k
    with gzip.open(P / f"gencode_latest/22_get_recount_qc/{o}/{s}.recount_qc.{p}.MD.gz", "rt", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        low = {c.lower(): c for c in rows.fieldnames}
        return k, {x["external_id"]: tuple(num(x.get(low.get(c))) for c in ("junction_count", "junction_coverage", SPL, SPL + "2")) for x in rows}


if __name__ == "__main__":
    scan = defaultdict(list)
    for f in (P / "final_checks/01_scan_sjout").glob("*.tsv"):
        with open(f) as fh:
            for line in fh:
                x = dict(zip(COLS, line.rstrip("\n").split("\t")))
                scan[x["organism"], x["source"], x["project"]].append(x)
    count, flagged, n = Counter(), [], Counter()
    with ProcessPoolExecutor(16) as ex:
        for k, q in ex.map(qc, sorted(scan), chunksize=50):
            shares = []
            for x in scan[k]:
                n[k[0], k[1]] += 1
                v = q.get(x["sample"])
                x["why"] = []
                if x["status"] != "ok":
                    x["why"].append(x["status"])
                if int(x["malformed"]):
                    x["why"].append("malformed lines")
                if int(x["unordered"]):
                    x["why"].append("unordered lines")
                if int(x["main_after"]) > 100:
                    x["why"].append("reads in later chromosomes")
                if v is None:
                    x["why"].append("not in recount_qc")
                    v = (None,) * 4
                elif (v[0], v[1]) != (int(x["junctions"]), int(x["unique"]) + int(x["multi"])):
                    x["why"].append("other totals in recount_qc")
                x["qc"] = v
                spl = (v[2] or 0) + (v[3] or 0)
                x["share"] = int(x["unique"]) / spl if spl >= 1000 else None
                if x["share"] is not None:
                    shares.append(x["share"])
            med = statistics.median(shares) if shares else None
            for x in scan[k]:
                x["median_share"] = med
                if x["share"] is not None and x["share"] < med / 2:
                    x["why"].append("small share of the splices")
                for w in x["why"]:
                    count[k[0], k[1], w] += 1
                if x["why"]:
                    flagged.append(x)
    with open(out / "flagged.tsv", "w") as fh:
        extra = ["junction_count", "junction_coverage", "splices", "splices2", "share", "median_share", "why"]
        print(*COLS, *extra, sep="\t", file=fh)
        for x in sorted(flagged, key=lambda x: [x[c] for c in COLS[:4]]):
            v = ["" if y is None else f"{y:g}" if isinstance(y, float) and y != int(y) else int(y) for y in x["qc"]]
            r = ["" if x[c] is None else f"{x[c]:.4f}" for c in ("share", "median_share")]
            print(*(x[c] for c in COLS), *v, *r, "; ".join(x["why"]), sep="\t", file=fh)
    with open(out / "summary.tsv", "w") as fh:
        print("organism", "source", "result", "samples", sep="\t", file=fh)
        for k in sorted(n):
            print(*k, "scanned", n[k], sep="\t", file=fh)
            for c in sorted(count):
                if c[:2] == k:
                    print(*c, count[c], sep="\t", file=fh)
    print(open(out / "summary.tsv").read())
