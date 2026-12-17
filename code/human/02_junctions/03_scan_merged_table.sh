#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=32G
#SBATCH --job-name=03_scan_merged_table
#SBATCH -c 16
#SBATCH -t 1-00:00:00
#SBATCH -o logs/03_scan_merged_table.txt
#SBATCH -e logs/03_scan_merged_table.txt
#SBATCH --mail-type=ALL

## Step 1.4 of human_plan.md: scan the merged 2020 junction table of SRA
## (srav3_human_junctions/all.sjs.merged.annotated.latest.tsv.gz, 138 GB,
## 228,692,736 junctions, local) for impossible counts. Each row is a junction
## in Snaptron format: id, chromosome, start, end, length, strand, annotated,
## left and right motifs, left and right annotations, samples
## (",rail_id:count,..."), sample count, coverage sum, average and median, and
## source dataset id. For every row it checks:
## * BAD_NF: not 17 columns; BAD_LEAD: the sample list does not start with ",";
##   BAD_ENTRY: a sample entry that is not rail_id:count with a positive count;
##   DUP_RAIL: a sample listed twice in one junction;
## * BAD_SAMPLE_COUNT and BAD_COVERAGE_SUM: the sample count and coverage sum
##   do not match the sample entries;
## * COUNT_IS_COORD: a count equal to the junction's start or end, as with the
##   2 bogus mouse counts from glued lines of cut STAR files;
## * LARGE: every count of 1,000,000 or more, to compare with the sample's
##   reads in 04_check_merged_table.R.
## It also totals the junctions and reads of every rail_id.
##
## Results, in processed-data/human/02_junctions/03_scan_merged_table/:
## * flags.tsv.gz: type, then the junction id and the values for that type
## * rails.tsv.gz: rail_id, junctions, reads
## * summary.tsv: rows read, and flags by type
##
## Usage: sbatch 03_scan_merged_table.sh (or, to test on the first rows,
## sbatch --export=ALL,TEST_ROWS=2000000 03_scan_merged_table.sh)

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
RECOUNT3=$(readlink -f "${MAINDIR}/raw-data/recount3")
TABLE="${RECOUNT3}/srav3_human_junctions/all.sjs.merged.annotated.latest.tsv.gz"
OUTDIR="${MAINDIR}/processed-data/human/02_junctions/03_scan_merged_table"
if [[ -n "${TEST_ROWS}" ]]; then
    OUTDIR="${OUTDIR}_test"
fi
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "/tmp/${USER}_03_scan_merged_table_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

cat > "${TMP}/scan.awk" <<'AWK'
BEGIN { FS = OFS = "\t" }
{
    nj++
    if (NF != 17) { print "BAD_NF", $1, NF; next }
    n = split($12, a, ",")
    if (a[1] != "") print "BAD_LEAD", $1
    cnt = 0; sum = 0; delete seen
    for (i = 2; i <= n; i++) {
        k = index(a[i], ":")
        r = substr(a[i], 1, k - 1)
        c = substr(a[i], k + 1)
        if (k == 0 || r !~ /^[0-9]+$/ || c !~ /^[0-9]+$/ || c + 0 == 0) { print "BAD_ENTRY", $1, $2, $3, $4, $6, a[i]; continue }
        c += 0
        cnt++; sum += c
        if (r in seen) print "DUP_RAIL", $1, $2, $3, $4, $6, r
        seen[r] = 1
        if (c == $3 || c == $4) print "COUNT_IS_COORD", $1, $2, $3, $4, $6, r, c
        if (c >= 1000000) print "LARGE", $1, $2, $3, $4, $6, r, c
        ne[r]++; ns[r] += c
    }
    if (cnt != $13) print "BAD_SAMPLE_COUNT", $1, cnt, $13
    if (sum != $14) print "BAD_COVERAGE_SUM", $1, sum, $14
}
END {
    print "SUMMARY", nj
    for (r in ne) printf "RAIL\t%s\t%d\t%.0f\n", r, ne[r], ns[r]
}
AWK

if [[ -n "${TEST_ROWS}" ]]; then
    reader() { pigz -dc "${TABLE}" | head -n "${TEST_ROWS}"; }
else
    reader() { pigz -dc "${TABLE}"; }
fi

reader |
    parallel --pipe --block 1G -j "${SLURM_CPUS_PER_TASK:-4}" "awk -f ${TMP}/scan.awk" |
    awk -F'\t' -v flags="${TMP}/flags.tsv" -v rails="${TMP}/rails.tsv" -v summ="${OUTDIR}/summary.tsv" '
        $1 == "RAIL" { ne[$2] += $3; ns[$2] += $4; next }
        $1 == "SUMMARY" { rows += $2; next }
        { print > flags; nf[$1]++ }
        END {
            for (r in ne) printf "%s\t%d\t%.0f\n", r, ne[r], ns[r] > rails
            print "type\tn" > summ
            print "rows\t" rows > summ
            for (t in nf) print t "\t" nf[t] > summ
        }'

touch "${TMP}/flags.tsv"
sort -k1,1 -k2,2n "${TMP}/flags.tsv" | gzip -n > "${OUTDIR}/flags.tsv.gz"
{
    echo -e "rail_id\tjunctions\treads"
    sort -k1,1n "${TMP}/rails.tsv"
} | gzip -n > "${OUTDIR}/rails.tsv.gz"

cat "${OUTDIR}/summary.tsv"
echo "Rails: $(($(zcat "${OUTDIR}/rails.tsv.gz" | wc -l) - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
