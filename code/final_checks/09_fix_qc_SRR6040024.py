"""New junction columns of recount_qc for SRR6040024 (SRP117703), from the junction files
with its realigned run (code/mouse/05_junctions/04_patch_junctions.sh). As
code/mouse/07_fix_auc/03_fix_added_qc.R did for the other 6 runs whose STAR junction file
was cut off: the number of junctions, the sum of their counts and its mean. The other
samples have to have their published values, computed in the same way.

Usage: srun -p katun --mem=2G python3 09_fix_qc_SRR6040024.py
Writes processed-data/final_checks/09_realign_SRR6040024: qc_values.tsv and release (not
in git)"""
import gzip
import subprocess
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
run, p = "SRR6040024", "SRP117703"
out = P / f"final_checks/09_realign_{run}"
path = f"sra/metadata/{p[-2:]}/{p}/sra.recount_qc.{p}.MD.gz"
jx = P / f"mouse/03_sync/01_sync_to_recount3/release/mouse/data_sources/sra/junctions/{p[-2:]}/{p}/sra.junctions.{p}.ALL."


def read(f):
    with gzip.open(f, "rt") as fh:
        return fh.read().rstrip("\n").split("\n")


ids = read(f"{jx}ID.gz")[1:]
n, s = [0] * len(ids), [0] * len(ids)
for line in read(f"{jx}MM.gz")[3:]:
    _, j, x = line.split("\t")
    n[int(j) - 1] += 1
    s[int(j) - 1] += int(x)
lines = read(P / "mouse/07_fix_auc/02_fix_intron_name/release" / path)
col = {c: i for i, c in enumerate(lines[0].split("\t"))}
new, same = [lines[0]], 0
with open(out / "qc_values.tsv", "w") as fh:
    print("project", "run", "column", "published", "new", sep="\t", file=fh)
    for line in lines[1:]:
        x = line.split("\t")
        j = ids.index(x[col["rail_id"]])
        v = {"junction_count": str(n[j]), "junction_coverage": str(s[j]), "junction_avg_coverage": f"{s[j] / n[j]:.12f}"}
        if x[col["external_id"]] == run:
            for c, y in v.items():
                print(p, run, c, x[col[c]], y, sep="\t", file=fh)
                x[col[c]] = y
        else:
            assert all(abs(float(x[col[c]]) - float(y)) <= 1e-6 * float(y) for c, y in v.items()), line
            same += 1
        new.append("\t".join(x))
assert sum(a != b for a, b in zip(lines, new)) == 1 and len(new) == len(ids) + 1
f = out / "release" / path
f.parent.mkdir(parents=True, exist_ok=True)
with gzip.open(f, "wt") as fh:
    fh.write("\n".join(new) + "\n")
print(open(out / "qc_values.tsv").read(), same, "other samples with their published values")
