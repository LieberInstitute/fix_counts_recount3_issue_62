"""Some runs were aligned more than once in 2019 and 2020, with tiny differences. The counts
and recount_qc come from one of the attempts, and the public BigWig file could be of
another one, as in the 7 files with another size of 12_bigwig_sizes.py. This compares the
public BigWig file of every run with 2 or more finished attempts with the one at
JHPCE that has the coverage of recount_qc, by checksum (ETag), whatever their size.

A run has more attempts if its backup folder has more than 1 .done marker, or if its
project is in more than 1 tranche.

Usage: sbatch 15_other_attempts.sh
Writes processed-data/final_checks/15_other_attempts: runs.tsv (all the runs compared)
and different.tsv"""
import csv
import gzip
import hashlib
import os
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
out = P / "final_checks/15_other_attempts"
out.mkdir(parents=True, exist_ok=True)
B = Path("/dcs04/hansen/data/recount3")
MIB = 1024 * 1024


def table(f):
    with gzip.open(f, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def markers(x):
    """Number of finished attempts in the backup folder of the run"""
    return sum(f.endswith(".done") for f in os.listdir(os.path.dirname(x["where"].rstrip("/"))))


def reader(f):
    if f.endswith(".zst"):
        p = subprocess.Popen(["zstd", "-dcq", f], stdout=subprocess.PIPE)
        return p.stdout
    return open(f, "rb")


def compare(x):
    names = [f for f in os.listdir(x["where"]) if f.endswith((".all.bw", ".all.bw.zst"))]
    f = os.path.join(x["where"], sorted(names, key=len)[0])
    etag = x["etag"]
    n = int(etag.split("-")[1]) if "-" in etag else 0
    for size in (8, 16, 5, 32, 64) if n else (0,):
        whole, parts, total = hashlib.md5(), [], 0
        with reader(f) as fh:
            while True:
                chunk = fh.read(size * MIB if n else MIB)
                if not chunk:
                    break
                total += len(chunk)
                if n:
                    parts.append(hashlib.md5(chunk).digest())
                else:
                    whole.update(chunk)
        found = f"{hashlib.md5(b''.join(parts)).hexdigest()}-{len(parts)}" if n else whole.hexdigest()
        if found == etag or not n or len(parts) == n:
            break
    return {**x, "file": f, "bytes": total, "same": found == etag, "same_size": total == int(x["public_bytes"])}


if __name__ == "__main__":
    rows = [x for x in table(P / "gencode_latest/15_list_samples/bigwigs.tsv.gz") if x["from"] == "backup"]
    print(len(rows), "BigWig files of the backups")
    tranches = defaultdict(set)
    for o in ("human", "mouse"):
        for t in (B / f"{o}_tranche_backups").glob("sra_*_v[0-9]_[0-9]"):
            for d in t.iterdir() if t.is_dir() else ():
                if d.is_dir() and len(d.name) == 2:
                    for p in os.listdir(d):
                        tranches[o, p].add(t.name)
    twice = {k for k, v in tranches.items() if len(v) > 1}
    print(len(twice), "projects in more than 1 tranche")
    with ThreadPoolExecutor(48) as ex:
        n = list(ex.map(markers, rows))
    pick = [x for x, i in zip(rows, n) if i > 1 or (x["organism"], x["project"]) in twice]
    print(len(pick), "runs to compare:", Counter((x["organism"], x["source"]) for x in pick), flush=True)
    public = {}
    want = {f"{x['organism']}/data_sources/{x['source']}/base_sums/{x['project'][-2:]}/{x['project']}/" for x in pick}
    for x in table(P / "final_checks/03_list_public/public.tsv.gz"):
        if "/base_sums/" in x["path"] and "/".join(x["path"].split("/")[:6]) + "/" in want:
            public[os.path.basename(x["path"])] = x
    missing = []
    for x in pick:
        y = public.get(f"{x['source']}.base_sums.{x['project']}_{x['sample']}.ALL.bw") or public.get(f"{x['source']}.base_sums.{x['project']}_{x['run']}.ALL.bw")
        if y is None:
            missing.append(x)
        else:
            x |= {"path": y["path"], "public_bytes": y["bytes"], "etag": y["etag"]}
    pick = [x for x in pick if "path" in x]
    print(len(missing), "without a public file of that name", missing[:2], flush=True)
    with ProcessPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as ex:
        res = list(ex.map(compare, pick, chunksize=8))
    cols = ["organism", "source", "project", "run", "path", "public_bytes", "bytes", "same_size", "same", "file"]
    for name, y in (("runs.tsv", res), ("different.tsv", [x for x in res if not x["same"]])):
        with open(out / name, "w") as fh:
            print(*cols, sep="\t", file=fh)
            for x in y:
                print(*(x[c] for c in cols), sep="\t", file=fh)
    for k, v in sorted(Counter((x["organism"], x["source"], "same file" if x["same"] else "same size, other contents" if x["same_size"] else "other size") for x in res).items()):
        print(*k, v, sep="\t")
