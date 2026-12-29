"""The weights of fingerprint.c. Usage: see 06_weights.sh

Writes, in processed-data/final_checks/06_weights (not in git):
* <organism>.<gene or exon>.<annotation>.rows: id and weight of each row
* <organism>.<gene or exon>.<annotation>.weights: weight and number of rows of each
  row of the per-run files
* same.<organism>.<gene or exon>.<old or new>.rows: the same weight for the genes with
  the same exons, and the exons, that are in both the old and the new annotation, and 0
  for the others
* single.<organism>.<gene or exon>.rows: the same weight for the genes with one exon
  segment and the exon with the same coordinates, and 0 for the others"""
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
P = main / "processed-data"
out = P / "final_checks/06_weights"
maps = P / "chr_sums/10_row_maps"
SETS = [("human", t, a) for t in ("gene", "exon") for a in ("G026", "G029", "F006", "R109", "ERCC", "SIRV")]
SETS += [("mouse", t, a) for t in ("gene", "exon") for a in ("M023", "ERCC", "SIRV")]


def random(n, seed):
    return np.random.default_rng(seed).integers(1, 2**64 - 1, size=n, dtype=np.uint64)


def pieces(o):
    ids, k = [], []
    with open(maps / f"{o}.pieces.tsv") as fh:
        for line in fh:
            a, b = line.split("\t")
            ids.append(a)
            k.append(int(b))
    return ids, np.array(k)


def rows(o, t, a):
    """id and ranges (first and last position) of each row. The spike-ins of mouse are
    those of human, by their coordinates"""
    f = maps / f"{o}.{t}.{a}.tsv"
    change = None
    if not f.exists():
        assert o == "mouse" and a in ("ERCC", "SIRV")
        f = maps / f"human.{t}.{a}.tsv"
        # Piece ids repeat between strands: by id and order among the sorted pieces
        def key(org):
            ids, k = pieces(org)
            x = sorted((int(k[i]), ids[i]) for i in range(len(ids)) if ids[i].startswith(a))
            seen, res = {}, []
            for j, y in x:
                seen[y] = seen.get(y, 0) + 1
                res.append((j, (y, seen[y])))
            return res
        mouse = {y: j for j, y in key("mouse")}
        human = key("human")
        assert {y for _, y in human} == set(mouse), a
        change = {j: mouse[y] for j, y in human}
    ids, r, first, last = [], [], [], []
    with open(f) as fh:
        for i, line in enumerate(fh):
            x = line.rstrip("\n").split("\t")
            ids.append(x[0])
            v = [int(y) for y in x[3:]]
            if change:
                v = [change[y] for y in v]
            assert len(v) == 2 * int(x[2])
            r += [i] * int(x[2])
            first += v[::2]
            last += v[1::2]
    return ids, np.array(r), np.array(first), np.array(last)


def one(s):
    seed, (o, t, a) = s
    ids, r, first, last = rows(o, t, a)
    w = random(len(ids), seed)
    _, k = pieces(o)
    n = len(k)
    res = np.zeros((n, 2), dtype=np.uint64)
    for j, x in enumerate((w[r], np.ones(len(r), dtype=np.uint64))):
        d = np.zeros(n + 1, dtype=np.uint64)
        np.add.at(d, first, x)
        np.subtract.at(d, last + 1, x)
        res[:, j] = np.cumsum(d, dtype=np.uint64)[:n][k]
    res.tofile(out / f"{o}.{t}.{a}.weights")
    write(f"{o}.{t}.{a}", ids, w)
    return f"{o} {t} {a}: {len(ids)} rows"


def write(name, ids, w):
    with open(out / f"{name}.rows", "w") as fh:
        fh.writelines(f"{a}\t{b}\n" for a, b in zip(ids, w.tolist() if hasattr(w, "tolist") else w))


def ids_of(f):
    x = subprocess.run(f"zcat '{f}' | tail -n +4 | cut -f 1", shell=True, check=True, stdout=subprocess.PIPE, text=True)
    return x.stdout.splitlines()


def pairs(o):
    old, new, p = {"human": ("G026", "G050", "SRP126664"), "mouse": ("M023", "M025", "SRP048898")}[o]
    for t in ("gene", "exon"):
        a = rows(o, t, old)[0]
        b = ids_of(main / f"release/files/{o}/data_sources/sra/{t}_sums/{p[-2:]}/{p}/sra.{t}_sums.{p}.{new}.gz")
        if t == "gene":
            same = dict(x.split("\t") for x in (out / f"same_genes.{o}.tsv").read_text().splitlines())
        else:
            c = set(b)
            same = {x: x for x in a if x in c}
        w = dict(zip(same, random(len(same), 1000).tolist()))
        back = {v: w[k] for k, v in same.items()}
        assert set(back) <= set(b) and len(set(b)) == len(b)
        write(f"same.{o}.{t}.old", a, once(a, w))
        write(f"same.{o}.{t}.new", b, [back.get(x, 0) for x in b])
        print(o, t, len(same), "in both annotations")
    g, r, first, last = rows(o, "gene", old)
    e, re, efirst, elast = rows(o, "exon", old)
    pos = {}
    for x, i, j in zip(re.tolist(), efirst.tolist(), elast.tolist()):
        pos.setdefault((i, j), e[x])
    n = np.bincount(r, minlength=len(g))
    wg, we = {}, {}
    for x, i, j in zip(r.tolist(), first.tolist(), last.tolist()):
        if n[x] == 1 and (i, j) in pos and pos[i, j] not in we:
            wg[g[x]] = we[pos[i, j]] = len(we)
    v = random(len(we), 2000).tolist()
    write(f"single.{o}.gene", g, [v[wg[x]] if x in wg else 0 for x in g])
    write(f"single.{o}.exon", e, once(e, {k: v[i] for k, i in we.items()}))
    print(o, len(we), "genes with one exon segment")


def once(ids, w):
    """Exon ids can be repeated, always with the same counts: use the first one"""
    w, res = dict(w), []
    for x in ids:
        res.append(w.pop(x, 0))
    return res


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as ex:
        a, b = ex.map(one, enumerate(SETS)), [ex.submit(pairs, o) for o in ("human", "mouse")]
        print(*a, sep="\n")
        [x.result() for x in b]
