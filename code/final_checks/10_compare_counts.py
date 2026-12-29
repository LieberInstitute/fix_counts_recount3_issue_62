"""Compares the checksums of the public gene and exon files (08_read_public.sh) with
those of the per-run files at JHPCE (07_per_run.sh), sample by sample. For the projects
without per-run files, compares the old annotation with the new one (G026 with G050, M023
with M025) in the genes and exons that are the same in both, and the genes with one exon
segment with their exon.

Usage: srun -p katun -c 12 --mem=60G python3 10_compare_counts.py
Writes, in processed-data/final_checks/10_compare_counts: summary.tsv, different.tsv
(each sample with another checksum, and both sums) and empty.tsv (samples without
counts at JHPCE, and their total coverage)"""
import gzip
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
D = P / "final_checks"
out = D / "10_compare_counts"
out.mkdir(parents=True, exist_ok=True)
ANN = {"human": ["G026", "G029", "F006", "R109", "ERCC", "SIRV"], "mouse": ["M023", "ERCC", "SIRV"]}


def read(f):
    with gzip.open(f, "rt") as fh:
        return [x.rstrip("\n").split("\t") for x in fh]


def expected(f):
    o = f.name.split(".")[0]
    keys = [(t, a) for t in ("gene", "exon") for a in ANN[o]]
    return [((o, p, s), status, {k: (v[2 * i], v[2 * i + 1]) for i, k in enumerate(keys)}) for p, s, status, *v in read(f)]


def parts(path):
    x = path.split("/")
    return x[0], x[2], x[3].split("_")[0], x[5], x[6].split(".")[-2]


if __name__ == "__main__":
    with ProcessPoolExecutor(12) as ex:
        per_run, per_project = {}, defaultdict(set)
        for res in ex.map(expected, sorted((D / "07_per_run").glob("*.tsv.gz"))):
            for k, status, v in res:
                assert k not in per_run
                per_run[k] = (status, v)
                per_project[k[:2]].add(k[2])
        rows = defaultdict(list)
        for s in ("newer", "exons", "genes"):
            for res in ex.map(read, sorted((D / "08_read_public").glob(f"{s}.*.tsv.gz"))):
                rows[s] += res
    n, files, different, errors = Counter(), defaultdict(set), [], []
    empty = {k for k, v in per_run.items() if v[0] == "empty"}
    for s in ("exons", "genes"):
        seen = defaultdict(set)
        for x in rows[s]:
            if x[1] == "ERROR":
                errors.append(x)
                continue
            path, _, sample, h, total = x
            o, source, t, p, a = parts(path)
            files[s, o, source, t, a].add(path)
            seen[path].add(sample)
            status, v = per_run.get((o, p, sample), ("no per-run file", None))
            k = (s, o, source, t, a)
            if status not in ("ok", "empty"):
                n[k, status] += 1
            elif v[t, a] == (h, total):
                n[k, "same" if status == "ok" else "same (no counts)"] += 1
            else:
                n[k, "different"] += 1
                different.append((*k, p, sample, v[t, a][1], total))
        for path, v in seen.items():
            o, source, t, p, a = parts(path)
            lack = per_project[o, p] - v
            if lack:
                n[(s, o, source, t, a), "at JHPCE, not in the file"] += len(lack)
    # Projects without per-run files
    val = {}
    for x in rows["newer"]:
        if x[1] == "ERROR":
            errors.append(x)
            continue
        path, kind, sample, h, total = x
        o, source, t, p, a = parts(path)
        val[o, source, p, sample, t, a, kind] = (h, total)
    old, new = {"human": "G026", "mouse": "M023"}, {"human": "G050", "mouse": "M025"}
    for k, v in sorted(val.items()):
        o, source, p, sample, t, a, kind = k
        if a != old[o]:
            continue
        if kind == "all":
            files["newer", o, source, t, a].add(p)
            if (o, source, p, sample, t, new[o], "same") not in val:
                n[("newer", o, source, t, a), "without new counts"] += 1
            continue
        if kind == "same":
            w = val.get((o, source, p, sample, t, new[o], "same"))
            what = "new annotation"
        else:
            if t == "exon":
                continue
            w = val.get((o, source, p, sample, "exon", a, "single"))
            what = "genes with 1 exon segment"
        if w is None:
            continue
        same = w == v
        n[("newer", o, source, t, a), f"{what}: {'same' if same else 'different'}"] += 1
        if not same:
            different.append(("newer: " + what, o, source, t, a, p, sample, w[1], v[1]))
    with open(out / "summary.tsv", "w") as fh:
        print("set", "organism", "source", "type", "annotation", "files", "result", "samples", sep="\t", file=fh)
        for (k, r), v in sorted(n.items()):
            print(*k, len(files[k]), r, v, sep="\t", file=fh)
    with open(out / "different.tsv", "w") as fh:
        print("set", "organism", "source", "type", "annotation", "project", "sample", "expected_sum", "public_sum", sep="\t", file=fh)
        for x in sorted(different):
            print(*x, sep="\t", file=fh)
    auc = {}
    for f in (P / "gencode_latest/21_all_auc").glob("auc.*.tsv"):
        with open(f) as fh:
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if (x[0], x[2], x[3]) in empty:
                    auc[x[3]] = x[4]
    with open(out / "empty.tsv", "w") as fh:
        print("organism", "project", "sample", "total_coverage_of_BigWig", sep="\t", file=fh)
        for k in sorted(empty):
            print(*k, auc.get(k[2], "no BigWig"), sep="\t", file=fh)
    print(open(out / "summary.tsv").read())
    print("Errors:", len(errors), *errors[:20], sep="\n")
    print("Different:", len(different), Counter(x[:5] for x in different))
