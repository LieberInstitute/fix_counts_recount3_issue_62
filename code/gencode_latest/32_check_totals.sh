#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=32_check_totals
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/32_check_totals.txt
#SBATCH -e logs/32_check_totals.txt

## Compares the sum over the disjoint exons of each sample of 30_count_all.sh with the
## total coverage of its BigWig file (21_all_auc.sh). It can't be higher (other than
## by rounding), nor be 0 if the sample has much coverage. Also counts the samples that
## have less than 5% of their coverage on exons. The realigned runs of 26_realign.sh
## are not compared, since 21_all_auc.sh read their damaged files.
##
## Usage: sbatch 32_check_totals.sh (also while 30_count_all.sh runs)

set -e -o pipefail
date
D="$(git rev-parse --show-toplevel)/processed-data/gencode_latest"
TMP=$(mktemp -d)
trap 'find "${TMP}" -delete' EXIT
awk -F'\t' -v OFS='\t' '
    NR == FNR { for (i = 1; i <= NF; i++) if ($i ~ /^[SED]RR[0-9]+$/) skip[$i]; next }
    { print $1, $2, $3, $4, ($4 in skip ? "NA" : $5) }' "${D}/24_list_damaged/runs.tsv" <(cat "${D}"/21_all_auc/auc.*.tsv) > "${TMP}/total"
find "${D}/30_count_all/all/checks" -name '*.tsv' -print0 | xargs -0 awk -F'\t' -v OFS='\t' '
    FNR == 1 { f = FILENAME; sub(/.*\//, "", f); split(f, a, "."); next }
    { print a[1], a[2], a[3], $2, $4 }' > "${TMP}/new"
awk -F'\t' -v OFS='\t' '
    NR == FNR { t[$1, $2, $3, $4] = $5; next }
    {
        n++
        k = $1 SUBSEP $2 SUBSEP $3 SUBSEP $4
        if (!(k in t)) { missing++; next }
        if (t[k] == "NA") { skipped++; next }
        total = t[k] + 0; x = $5 + 0
        if (x > total * 1.000001 + 16) { over++; print "above the total", $0, total }
        if (x == 0 && total > 1e5) { zero++; print "0", $0, total }
        if (total > 1e8 && x < 0.05 * total) { low++; p[$1 " " $2 " " $3]++ }
        if (total > 0) { s[$1] += x; S[$1] += total }
    }
    END {
        print n + 0 " samples: " over + 0 " above the total, " zero + 0 " with 0, " low + 0 " below 5%, " skipped + 0 " realigned, " missing + 0 " without a total"
        for (o in s) printf "%s: %.1f%% of all the coverage\n", o, 100 * s[o] / S[o]
        for (i in p) print "below 5%", i, p[i]
    }' "${TMP}/total" "${TMP}/new"
date
