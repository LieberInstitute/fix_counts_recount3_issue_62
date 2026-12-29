"""Builds the release folder, release/files, with all the files to upload to the recount3
mirrors: hard links to the outputs of the other scripts of this repository, with the
layout of recount3/release. So they take no more space, but they are the same files:
changing one changes the other.

Only has files with changes: the ERCC and SIRV files that were made again but have the
same counts as the published ones are not included, after comparing their contents.
Does not use processed-data/human/05_fix_exons, whose files are wrong.

Usage: srun -p katun -c 16 --mem=8G python3 03_build.py
Writes release/files (not in git) and processed-data/release/03_build: files.tsv (path in
the release, change, organism, source, project, and original file; not in git) and
same_as_published.tsv, with the files that are not included"""
import csv
import gzip
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
dest = main / "release/files"
out = P / "release/03_build"
out.mkdir(parents=True, exist_ok=True)
files, same = {}, []


def tree(root):
    """All the files of a folder, as paths relative to it"""
    root = str(root)
    x = [os.path.relpath(os.path.join(d, f), root) for d, _, fs in os.walk(root) for f in fs]
    assert x, root
    return sorted(x)


def add(path, change, f, replace=False):
    """path: in the release; f: the original file"""
    assert (path in files) == replace, path
    files[path] = (change, str(f))


def table(f, header=None):
    with open(f, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", fieldnames=header))


# Mouse: issue 62, and the junction files of the 33 projects with samples added or replaced
root = P / "mouse/03_sync/01_sync_to_recount3/release"
for x in tree(root):
    if "/SRP117703/" in x:  # SRR6040024, whose STAR junction file was cut off (code/final_checks)
        add(x, "mouse_SRP117703_junctions", root / x)
    else:
        add(x, "mouse_issue62_junctions" if "/junctions/" in x else "mouse_issue62_counts", root / x)
# Projects made again from the per-run files, and the genes of SRP076277
root = P / "chr_sums/11_remake"
name = {"tranche4": "human_tranche4_exons", "tranche9": "human_tranche9_exons", "mouse8": "mouse_tranche8_counts"}
sets = {(x["o"], x["p"]): name[x["s"]] for x in table(root / "projects.tsv", ["o", "p", "s", "n", "d"])}
published = {(x["o"], x["p"]): x["d"] for x in table(root / "projects.tsv", ["o", "p", "s", "n", "d"])}
changed = {(o, p): {x["annotation"] for x in table(root / f"changes/{o}.{p}.tsv")} for o, p in sets}
sets["human", "SRP076277"] = "human_SRP076277_genes"
published["human", "SRP076277"] = str(P / "chr_sums/15_fix_genes/published")
changed["human", "SRP076277"] = {x["annotation"] for x in table(P / "chr_sums/15_fix_genes/changes.tsv")}
for x in tree(root / "release"):
    o, _, _, kind, _, p, f = x.split("/")
    if f"{kind[:4]}.{f.split('.')[-2]}" in changed[o, p]:
        add(x, sets[o, p], root / "release" / x)
    else:
        same.append((x, str(root / "release" / x), published[o, p] + "/" + f))
# Junctions of 3 LIBD projects, and of SRR6757165
root = P / "human/02_junctions/08_bsp_fix_mm/release"
for x in tree(root):
    add("human/data_sources/" + x, "human_LIBD_junctions", root / x)
root = P / "human/07_realign/04_patch_junctions/release"
for x in tree(root):
    add(x, "human_SRP133209_junctions", root / x)
# recount_qc
root = P / "human/06_fix_auc/01_auc_from_bigwig/release"
for x in tree(root):
    add("human/data_sources/" + x, "human_qc", root / x)
root = P / "human/07_realign/07_fix_qc/release"
for x in tree(root):
    add(x, "human_qc", root / x)
root = P / "mouse/07_fix_auc/02_fix_intron_name/release"
for x in tree(root):
    add("mouse/data_sources/" + x, "mouse_qc", root / x)
root = P / "mouse/07_fix_auc/03_fix_added_qc/release"
for x in tree(root):
    add("mouse/data_sources/" + x, "mouse_qc", root / x, replace=True)
root = P / "final_checks/09_realign_SRR6040024/release"
for x in tree(root):
    add("mouse/data_sources/" + x, "mouse_qc", root / x, replace=True)
# List of all the LIBD samples
root = P / "release/10_libd_project_list/release"
for x in tree(root):
    add(x, "human_project_list", root / x)
# List of all the mouse samples
root = P / "release/01_project_list/release"
for x in tree(root):
    add(x, "mouse_project_list", root / x)
# BigWig files
for x in table(P / "release/02_bigwigs/bigwigs.tsv"):
    if x["same_as_public"] == "False":
        add(x["path"], "bigwigs", main / x["file"])
# BigWig files of another alignment than the counts
root = P / "final_checks/16_copy_bigwigs/release"
for x in tree(root):
    add(x, "bigwigs", root / x)
# New annotations
root = P / "gencode_latest/13_unique_exons/release"
for x in tree(root):
    add(x, "new_annotations", root / x)
root = P / "gencode_latest/30_count_all/all"
for x in tree(root / "human"):
    add("human/" + x, "new_counts", root / "human" / x)
for x in tree(root / "mouse"):
    add("mouse/" + x, "new_counts", root / "mouse" / x)


def content(f):
    with gzip.open(f) as fh:
        return fh.read()


def is_same(x):
    return x[0] if content(x[1]) != content(x[2]) else None


def link(x):
    path, (_, f) = x
    to = dest / path
    to.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(f, to)
    except FileExistsError:
        assert os.path.samefile(f, to), f"{to} is not {f}"


with ThreadPoolExecutor(16) as ex:
    bad = [x for x in ex.map(is_same, same) if x]
    assert not bad, f"Changed, but not in the list of changes: {bad[:5]}"
    print(f"{len(same)} files have the published counts, and are not included")
    list(ex.map(link, files.items()))
assert set(tree(dest)) == set(files)
with open(out / "files.tsv", "w") as fh:
    print("path", "change", "organism", "source", "project", "file", sep="\t", file=fh)
    for path, (change, f) in sorted(files.items()):
        s = path.split("/")
        src = s[2] if s[1] == "data_sources" else ""
        project = s[5] if len(s) > 6 else ""
        print(path, change, s[0], src, project, os.path.relpath(f, main), sep="\t", file=fh)
with open(out / "same_as_published.tsv", "w") as fh:
    print("path", file=fh)
    for x in sorted(same):
        print(x[0], file=fh)
n = {}
for change, _ in files.values():
    n[change] = n.get(change, 0) + 1
for k, v in sorted(n.items()):
    print(v, k, sep="\t")
print(len(files), "files")
