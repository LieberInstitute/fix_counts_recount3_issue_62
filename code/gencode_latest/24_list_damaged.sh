#!/bin/bash

## Lists the samples whose BigWig file megadepth can't read completely, from the
## results of 21_all_auc.sh so far, to realign them (25_download_sra.sh and
## 26_realign.sh). Once 23_compare_all_auc.R is done, also the ones whose total
## coverage is not the one of recount_qc, since megadepth doesn't always report an
## error (SRR6461393: 9,993 exons with wrong counts and no errors). Runs in the list
## keep their row number, so this can be run again while 21_all_auc.sh is running.
##
## Writes processed-data/gencode_latest/24_list_damaged/runs.tsv: organism, project,
## run, folder of its files in the backups, and bytes of its .sra file on SRA's
## public AWS bucket
##
## Usage: bash 24_list_damaged.sh

set -e -o pipefail
export LC_ALL=C
D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
OUT="${D}/24_list_damaged/runs.tsv"
mkdir -p "${OUT%/*}"
touch "${OUT}"
TMP=$(mktemp)
find "${D}/21_all_auc" \( -name 'auc.*.tsv' -o -name 'block.*.done' \) -exec cat {} + |
    awk -F'\t' -v OFS='\t' '$5 == "NA" || $6 > 0 || $7 != 0 { print $1, $3, $4 }' > "${TMP}.all"
DIFFERENT="${D}/23_compare_all_auc/different.tsv"
if [[ -f "${DIFFERENT}" ]]; then
    awk -F'\t' -v OFS='\t' '
        NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
        $c["result"] == "different" || $c["result"] == "BigWig is empty" { print $c["organism"], $c["project"], $c["sample"] }' "${DIFFERENT}" >> "${TMP}.all"
fi
sort -u "${TMP}.all" > "${TMP}"
zcat "${D}/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' '
    FILENAME == ARGV[1] { old[$1, $2, $3]; next }
    FILENAME == ARGV[2] { if (!(($1, $2, $3) in old)) new[$1, $2, $3]; next }
    ($1, $3, $7) in new { print $1, $3, $4, $5, $6, $2 }' "${OUT}" "${TMP}" - |
    while IFS=$'\t' read -r organism project run where from source; do
        [[ "${source}" == sra && "${from}" == backup ]] || { echo "Not a backup of SRA: ${organism} ${source} ${project} ${run} ${from}" >&2; continue; }
        bytes=$(curl -sfI --retry 5 "https://sra-pub-run-odp.s3.amazonaws.com/sra/${run}/${run}" < /dev/null | tr -d '\r' | awk 'tolower($1) == "content-length:" { print $2 }')
        printf '%s\t%s\t%s\t%s\t%s\n' "${organism}" "${project}" "${run}" "${where}" "${bytes:-NA}"
    done >> "${OUT}"
find "${TMP}" "${TMP}.all" -delete
awk -F'\t' '{ n[$1 " " $2]++; b[$1 " " $2] += $5 } END { for (i in n) print i, n[i], "runs,", b[i] / 1e9, "GB" }' "${OUT}"
