## Writes the mouse recount_qc files with intron_sum_% instead of Iintron_sum_%:
## see 02_fix_intron_name.sh, which runs this script

import collections
import glob
import gzip
import multiprocessing
import os
import sys

main = sys.argv[1]
published = "processed-data/gencode_latest/22_get_recount_qc/mouse"
fixes = "processed-data/mouse/07_fix_auc"
## Files with other fixes, to be used instead of the published ones
other_fix = {
    "SRP150473": fixes + "/01_fix_auc/release/sra/metadata/73/SRP150473/sra.recount_qc.SRP150473.MD.gz"
}
wrong, right = b"Iintron_sum_%", b"intron_sum_%"


def fix(name):
    source, _, project = name.split(".")[:3]
    f_in = other_fix.get(project, published + "/" + name)
    with gzip.open(os.path.join(main, f_in), "rb") as f:
        header, sep, body = f.read().partition(b"\n")
    columns = header.split(b"\t")
    n = len(body.splitlines())
    if columns.count(right) == 1 and wrong not in columns:
        return project, n, "right", f_in, ""
    if columns.count(wrong) != 1 or right in columns:
        raise ValueError("Unexpected columns in " + f_in)
    columns[columns.index(wrong)] = right
    f_out = "{}/02_fix_intron_name/release/{}/metadata/{}/{}/{}".format(fixes, source, project[-2:], project, name)
    path = os.path.join(main, f_out)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wb") as f:
        f.write(b"\t".join(columns) + sep + body)
    return project, n, "fixed", f_in, f_out


if __name__ == "__main__":
    names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(main, published, "*.recount_qc.*.MD.gz")))
    with multiprocessing.Pool(16) as pool:
        res = pool.map(fix, names, chunksize=50)
    with open(os.path.join(main, fixes, "02_fix_intron_name/files.tsv"), "w") as f:
        f.write("project\tsamples\tstatus\toriginal\tnew\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in res)
    print(collections.Counter(r[2] for r in res))
    print("Right already:", *[r[0] for r in res if r[2] == "right"])
