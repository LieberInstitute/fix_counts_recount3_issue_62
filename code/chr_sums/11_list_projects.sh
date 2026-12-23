#!/bin/bash

## Lists the projects to remake and their samples, for 11_remake.sh.
##
## Usage: bash 11_list_projects.sh
## Writes, in processed-data/chr_sums/11_remake:
## * projects.tsv: organism, project, set (tranche4, tranche9 or mouse8), samples, and
##   folder of the published files
## * samples.tsv (not in git): organism, project, sample, and folder of its per-run
##   files

set -e -o pipefail
export LC_ALL=C
D="$(git rev-parse --show-toplevel)/processed-data"
OUT="${D}/chr_sums/11_remake"
mkdir -p "${OUT}"
{
    awk -F'\t' -v OFS='\t' -v d="${D}/human/05_fix_exons/published" '{ print $1, $3, "tranche4", d "/" substr($3, length($3) - 1) "/" $3 }' "${D}/chr_sums/01_list_files/before_fix.tsv"
    ## The published files of SRP087349 and SRP109039 are right: remaking them changed
    ## nothing. 13_unmatched.R couldn't tell, because other projects have samples with
    ## the same sums
    cut -f 1,2 "${D}/chr_sums/08_fix_sizes/sizes.tsv" | sort -u | grep -v -w -e SRP087349 -e SRP109039 | awk -F'\t' -v OFS='\t' -v d="${D}/chr_sums/09_download" '{ print $1, $2, ($1 == "human" ? "tranche9" : "mouse8"), d "/" $1 }'
} > "${OUT}/list.tmp"
zcat "${D}/gencode_latest/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' 'NR == FNR { k[$1 FS $2] = 1; next } $2 == "sra" && ($1 FS $3) in k { print $1, $3, $7, $5 }' "${OUT}/list.tmp" - > "${OUT}/samples.tsv"
awk -F'\t' -v OFS='\t' 'NR == FNR { n[$1 FS $2]++; next } { print $1, $2, $3, n[$1 FS $2] + 0, $4 }' "${OUT}/samples.tsv" "${OUT}/list.tmp" | sort -t$'\t' -k4,4nr -k2,2 > "${OUT}/projects.tsv"
find "${OUT}/list.tmp" -delete
awk -F'\t' '{ n[$3]++; s[$3] += $4; if ($4 > 500) l[$3]++ } END { for (i in n) print i, n[i], "projects,", s[i], "samples,", l[i] + 0, "projects with more than 500" }' "${OUT}/projects.tsv"
awk -F'\t' '$4 !~ /\// { print "No per-run files:", $0 }' "${OUT}/samples.tsv" | head
