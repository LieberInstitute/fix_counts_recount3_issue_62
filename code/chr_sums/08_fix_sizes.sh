#!/bin/bash

## Sizes of the published files of the projects with errors at the end of chrY
## (HEAD requests, nothing is downloaded): the exon files of the 6 annotations for
## the human projects of tranche 9 (code/human/08_chrY_exons, 06_compare_tables.R
## and 13_unmatched.R), and the gene and
## M023 gene and exon files of the mouse projects of tranche 8
## (07_mouse_chrY.R).
##
## Usage: bash 08_fix_sizes.sh
## Writes processed-data/chr_sums/08_fix_sizes/sizes.tsv (organism, project,
## type, annotation, HTTP code, bytes, URL)

set -e -o pipefail
export LC_ALL=C
D="$(git rev-parse --show-toplevel)/processed-data"
mkdir -p "${D}/chr_sums/08_fix_sizes"
S3="https://recount-opendata.s3.amazonaws.com/recount3/release"
head_size() {
    local url="$1" i=0
    shift
    curl -sS -I --retry 5 "${url}" | tr -d '\r' | awk -v OFS='\t' -v r="$*" -v u="${url}" '
        /^HTTP/ { c = $2 } tolower($1) == "content-length:" { b = $2 } END { gsub(" ", "\t", r); print r, c, b, u }'
}
export -f head_size
{
    {
        zcat "${D}/human/08_chrY_exons/03_compare/samples.9.tsv.gz" | tr -d "\"" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["differ"] != "NA" && $c["differ"] > 0 { print $c["project"] }'
        ## 6 more projects, whose samples could not be matched by their chrM sums
        zcat "${D}/chr_sums/06_compare_tables/9.differences.tsv.gz" | tail -n +2 | cut -f 1
        awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["result"] == "right except in chrY" { print $c["project"] }' "${D}/chr_sums/13_unmatched.tsv"
    } | sort -u |
        while read -r p; do for a in G026 G029 F006 R109 ERCC SIRV; do echo "human ${p} exon ${a}"; done; done
    awk -F'\t' 'NR > 1 && $4 == "chrY" { print $1 }' "${D}/chr_sums/07_mouse_chrY/projects.tsv" |
        while read -r p; do for t in gene exon; do echo "mouse ${p} ${t} M023"; done; done
} | while read -r o p t a; do echo "${S3}/${o}/data_sources/sra/${t}_sums/${p: -2}/${p}/sra.${t}_sums.${p}.${a}.gz ${o} ${p} ${t} ${a}"; done |
    xargs -P 16 -L 1 bash -c 'head_size "$@"' _ | sort > "${D}/chr_sums/08_fix_sizes/sizes.tsv"
awk -F'\t' '{ k = $1 " " $3 " " $4 " HTTP " $5; n[k]++; b[k] += $6; s += $6; t[$1] += $6 } END { for (k in n) print k, n[k], b[k] / 1e9 " GB"; for (o in t) print o, t[o] / 1e9 " GB" }' "${D}/chr_sums/08_fix_sizes/sizes.tsv" | sort
