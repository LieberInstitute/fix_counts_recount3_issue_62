#!/bin/bash

## The hg38 references of the recount-unify (Monorail unifier) for
## 03_unify_SRR6757165.sh. The ones at
## /dcs04/hansen/data/recount3/monorail-external/hg38_unify were fetched on
## 2020-06-19 by an older get_unify_refs.sh, and lack the files that
## recount-unify 1.1.1 needs or uses in its checks (exon bitmasks, row counts,
## gene orders), which the current get_unify_refs.sh fetches (as in
## processed-data/mouse/01_setup/02_get_unify_refs for grcm38). The 2020
## files are the same as the current ones (annotated_junctions.tsv.gz has the
## same md5, and recount_pump.chr_sizes.tsv, blank_exon_sums and
## disjoint2exons2genes.rejoin_genes.bed equal the current ones once
## decompressed, checked on 2026-12-21), so this copies them and downloads
## only the 10 missing files (about 40 MB), decompressed as get_unify_refs.sh
## does.
##
## Writes processed-data/human/07_realign/00_get_unify_refs/hg38_unify (not
## in git; the container cannot follow links, so the files are copied) and
## its md5.txt (in git).
##
## Usage (from this directory, on a compute node): bash 00_get_unify_refs.sh

set -e

MAINDIR=$(git rev-parse --show-toplevel)
OLD=/dcs04/hansen/data/recount3/monorail-external/hg38_unify
OUT="${MAINDIR}/processed-data/human/07_realign/00_get_unify_refs/hg38_unify"
URL=https://genome-idx.s3.amazonaws.com/recount/recount-ref/hg38_unify
mkdir -p "${OUT}"

for f in annotated_junctions.tsv.gz blank_exon_sums disjoint2exons2genes.bed disjoint2exons2genes.rejoin_genes.bed disjoint2exons.bed exons.w_header.bed.gz recount_pump.chr_sizes.tsv recount_pump.fa; do
    [[ -e "${OUT}/${f}" ]] || cp "${OLD}/${f}" "${OUT}/${f}"
done

cd "${OUT}"
for f in exon_bitmasks.tsv.gz exon_bitmask_coords.tsv.gz disjoint2exons2genes.G026.sorted.cut.bed.gz \
    G026.gene_sums.gene_order.tsv.gz G029.gene_sums.gene_order.tsv.gz R109.gene_sums.gene_order.tsv.gz \
    F006.gene_sums.gene_order.tsv.gz ERCC.gene_sums.gene_order.tsv.gz SIRV.gene_sums.gene_order.tsv.gz; do
    if [[ ! -e "${f%.gz}" ]]; then
        curl -sSfL --retry 5 --retry-connrefused -o "${f}" "${URL}/${f}"
        gunzip "${f}"
    fi
done
[[ -e gene_exon_annotation_row_counts.tsv ]] || curl -sSfL --retry 5 -o gene_exon_annotation_row_counts.tsv "${URL}/gene_exon_annotation_row_counts.tsv"

md5sum * > ../md5.txt
cat ../md5.txt
ls -l
