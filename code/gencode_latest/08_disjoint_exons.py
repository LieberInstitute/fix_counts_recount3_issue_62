"""Tests disjoint exons for GENCODE v50 (see 08_disjoint_exons.sh).

disjoin <bed> <out>: splits all the exons of the annotation, of any gene and
  strand, at every exon start and end, as the unifier does (coverage has no
  strand), and keeps the pieces covered by an exon.
compare <bed> <bed sums> <disjoint bed> <disjoint sums>: exon and gene sums
  from the disjoint exons against those from the rows of the BED file.
"""
import sys
from bisect import bisect_left
from collections import defaultdict


def read_bed(path):
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""


def disjoin(bed, out):
    exons = defaultdict(set)
    for c, s, e, name in read_bed(bed):
        if not name.endswith("|exon_segment"):
            exons[c].add((s, e))
    n = 0
    with open(out, "w") as fh:
        for c in sorted(exons):
            delta = defaultdict(int)
            for s, e in exons[c]:
                delta[s] += 1
                delta[e] -= 1
            cuts = sorted(delta)
            depth = 0
            for a, b in zip(cuts, cuts[1:]):
                depth += delta[a]
                if depth:
                    fh.write(f"{c}\t{a}\t{b}\n")
                    n += 1
    print(f"{sum(map(len, exons.values()))} exon intervals, {n} disjoint exons")


def compare(bed, bed_sums, dis, dis_sums):
    starts, cum = defaultdict(list), defaultdict(lambda: [0.0])
    with open(dis_sums) as fh:
        for (c, s, _, _), v in zip(read_bed(dis), fh):
            starts[c].append(s)
            cum[c].append(cum[c][-1] + float(v))
    rows = diff = big = 0
    largest = 0.0
    genes = [defaultdict(float), defaultdict(float)]
    with open(bed_sums) as fh:
        for (c, s, e, name), v in zip(read_bed(bed), fh):
            v = float(v)
            i, j = bisect_left(starts[c], s), bisect_left(starts[c], e)
            assert starts[c][i] == s
            d = cum[c][j] - cum[c][i]
            rows += 1
            if v != d:
                diff += 1
                big += max(v, d) > 2**24
                largest = max(largest, abs(v - d))
            if name.count("|") == 2:
                g = name.split("|")[0]
                genes[0][g] += v
                genes[1][g] += d
    gd = [g for g in genes[0] if genes[0][g] != genes[1][g]]
    print(f"rows {rows}, different {diff} ({big} with a sum above 2^24), "
          f"largest difference {largest}; genes {len(genes[0])}, different {len(gd)}")


if __name__ == "__main__":
    {"disjoin": disjoin, "compare": compare}[sys.argv[1]](*sys.argv[2:])
