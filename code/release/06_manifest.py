"""Checks the release folder and documents what is new in it, from the outputs of
03_build.py, 04_md5.sh and 05_public_files.py.

Checks:
* every file was read, and decompresses (or is a BigWig file)
* the mouse files of issue 62 have the md5 sums of when they were made
* the files that should be new are not in the public release, and the others are, with
  other contents
* every project of the new annotations has all its files

Usage: srun -p katun --mem=8G python3 06_manifest.py
Writes, in release: manifest.tsv.gz (one row per file), md5sums.txt.gz,
changed_samples.tsv.gz (one row per sample and type of change), and summary.tsv"""
import csv
import gzip
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
rel = main / "release"
csv.field_size_limit(sys.maxsize)


def table(f, header=None, delimiter="\t"):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter, fieldnames=header))


files = table(P / "release/03_build/files.tsv")
md5 = {}
for f in (P / "release/04_md5").glob("*.tsv"):
    for x in table(f, ["path", "bytes", "md5", "ok"]):
        assert x["path"] not in md5 and x["ok"] == "True", x
        md5[x["path"]] = x
assert set(md5) == {x["path"] for x in files}
issue62 = {x["file"]: x["md5"] for x in table(P / "mouse/03_sync/02_release_manifest/release_files.tsv") if x["written"] == "TRUE"}
assert all(md5[k]["md5"] == v for k, v in issue62.items())
assert set(issue62) == {x["path"] for x in files if x["change"].startswith("mouse_issue62")}

public = {x["path"]: x for x in table(P / "release/05_public_files/public.tsv.gz")}
for x in files:
    x |= {k: md5[x["path"]][k] for k in ("bytes", "md5")}
    old = public.get(x["path"])
    x["action"] = "replace" if old else "add"
    x["public_bytes"], x["public_etag"], x["public_date"] = (old["bytes"], old["etag"], old["date"]) if old else ("", "", "")
    assert (x["action"] == "add") == (x["change"] in ("new_counts", "new_annotations")), x
    if old and "-" not in old["etag"]:
        assert old["etag"] != x["md5"], x
# Uploaded in parts: the ETag is not the md5 sum. Another size, or another checksum
check = [x for x in files if "-" in x["public_etag"] and x["bytes"] == x["public_bytes"] and x["change"] != "bigwigs"]
for x in check:
    r = subprocess.run([sys.executable, str(main / "code/gencode_latest/s3_etag.py"), str(rel / "files" / x["path"]), x["public_etag"]], capture_output=True)
    assert r.returncode == 1, x
print(f"{len(check)} files uploaded in parts have the size of the public ones, but other contents")

# New annotations
have = {x["path"] for x in files}
want = set()
for x in table(P / "gencode_latest/15_list_samples/projects.tsv", ["o", "s", "p", "n"]):
    for a in ("G050", "R202611") if x["o"] == "human" else ("M025",):
        for k in ("gene_sums", "exon_sums"):
            want.add(f"{x['o']}/data_sources/{x['s']}/{k}/{x['p'][-2:]}/{x['p']}/{x['s']}.{k}.{x['p']}.{a}.gz")
assert want == {x["path"] for x in files if x["change"] == "new_counts"}

cols = ["path", "action", "change", "organism", "source", "project", "bytes", "md5", "public_bytes", "public_etag", "public_date"]
with gzip.open(rel / "manifest.tsv.gz", "wt") as fh:
    print(*cols, sep="\t", file=fh)
    for x in files:
        print(*(x[c] for c in cols), sep="\t", file=fh)
with gzip.open(rel / "md5sums.txt.gz", "wt") as fh:
    for x in files:
        print(f"{x['md5']}  {x['path']}", file=fh)

# Samples with changes in the files that recount3 already had
s = set()
for f in (P / "mouse/03_sync/01_sync_to_recount3/comparisons").glob("*/*/comparison_with_published.tsv"):
    for x in table(f):
        if x["annotation"] == "M023":
            if x["in_published"] == "FALSE":
                s.add(("mouse", "sra", x["project"], x["sample"], "genes and exons", "added"))
            elif int(x["n_rows_different"] or 0):
                s.add(("mouse", "sra", x["project"], x["sample"], "exons" if x["type"] == "exon" else "genes", "corrected"))
added = [x.split("\t") for x in (P / "gencode_latest/15_list_samples/added.tsv").read_text().splitlines()]
for p, r in added:
    s.add(("mouse", "sra", p, r, "genes and exons", "added"))
    s.add(("mouse", "sra", p, r, "junctions", "added"))
kinds = {"mouse8": ("mouse", ["genes", "exons"]), "tranche4": ("human", ["exons"]), "tranche9": ("human", ["exons"])}
chr_changes = defaultdict(set)
for x in table(P / "chr_sums/12_check_remake/samples.tsv"):
    if x["changed"] == "TRUE":
        chr_changes[x["project"]].add((x["set"], x["sample"]))
for p, y in chr_changes.items():
    o = kinds[next(iter(y))[0]][0]
    for x in table(P / f"chr_sums/11_remake/changes/{o}.{p}.tsv"):
        s.add((o, "sra", p, x["sample"], "genes" if x["annotation"].startswith("gene") else "exons", "corrected"))
    assert {r for _, r in y} == {z[3] for z in s if z[2] == p and z[0] == o}, p
s.add(("human", "sra", "SRP076277", "SRR3647494", "genes", "corrected"))
for f in list((P / "mouse/03_sync/01_sync_to_recount3/comparisons").glob("*/*/junctions_replaced_samples.tsv")) + list((P / "human/07_realign/04_patch_junctions/comparisons").glob("*/*/junctions_replaced_samples.tsv")):
    for x in table(f):
        s.add(("human" if "human" in f.relative_to(P).parts else "mouse", "sra", x["project"], x["sample"], "junctions", "corrected"))
for p in ("BSP1_DLPFC", "BSP2_DLPFC", "BSP2_HIPPO"):
    for x in table(P / f"gencode_latest/22_get_recount_qc/human/LIBD.recount_qc.{p}.MD.gz"):
        s.add(("human", "LIBD", p, x["external_id"], "junctions", "corrected"))
qc = {("mouse", x["project"], x["run"]) for x in table(P / "mouse/07_fix_auc/03_fix_added_qc/values.tsv")}
qc |= {("mouse", "SRP150473", "SRR7334195"), ("human", "SRP131037", "SRR6496905"), ("human", "SRP133209", "SRR6757165"), ("mouse", "SRP117703", "SRR6040024")}
for o, p, r in qc:
    s.add((o, "sra", p, r, "recount_qc", "corrected"))
for x in table(P / "release/02_bigwigs/bigwigs.tsv"):
    if x["same_as_public"] == "False":
        s.add((x["organism"], "sra", x["project"], x["run"], "BigWig", "corrected"))
for x in table(P / "final_checks/15_other_attempts/different.tsv"):
    s.add((x["organism"], x["source"], x["project"], x["run"], "BigWig", "corrected"))
# One row for the genes and exons of a sample
by = defaultdict(set)
for o, src, p, r, what, how in s:
    by[o, src, p, r].add((what, how))
with gzip.open(rel / "changed_samples.tsv.gz", "wt") as fh:
    print("organism", "source", "project", "external_id", "genes", "exons", "junctions", "recount_qc", "BigWig", sep="\t", file=fh)
    count = Counter()
    for k, v in sorted(by.items()):
        if ("genes and exons", "added") in v:
            v |= {("genes", "added"), ("exons", "added")}
            v -= {("genes and exons", "added"), ("genes", "corrected"), ("exons", "corrected")}
        d = dict(v)
        row = [d.get(c, "") for c in ("genes", "exons", "junctions", "recount_qc", "BigWig")]
        print(*k, *row, sep="\t", file=fh)
        for c, y in zip(("genes", "exons", "junctions", "recount_qc", "BigWig"), row):
            if y:
                count[k[0], c, y] += 1
print(len(by), "samples with changes:")
for k, v in sorted(count.items()):
    print("  ", *k, v)

with open(rel / "summary.tsv", "w") as fh:
    print("change", "action", "organism", "files", "projects", "GB", sep="\t", file=fh)
    g = defaultdict(list)
    for x in files:
        g[x["change"], x["action"], x["organism"]].append(x)
    for k, v in sorted(g.items()):
        row = [*k, len(v), len({x["project"] for x in v} - {""}), f"{sum(int(x['bytes']) for x in v) / 1e9:.2f}"]
        print(*row, sep="\t", file=fh)
        print(*row, sep="\t")
print(len(files), "files,", f"{sum(int(x['bytes']) for x in files) / 1e9:.1f} GB")
