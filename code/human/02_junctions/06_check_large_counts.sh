#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=16G
#SBATCH --job-name=06_check_large_counts
#SBATCH -c 16
#SBATCH -t 0-06:00:00
#SBATCH -o logs/06_check_large_counts.txt
#SBATCH -e logs/06_check_large_counts.txt
#SBATCH --mail-type=ALL

## Are the large counts of the merged SRA human junction table real? In
## mouse, 2 counts in the merged table were impossible. 03_scan_merged_table.sh
## flagged the 8,183 counts of 1,000,000 or more (LARGE). For each of them,
## this reads, from the per-run files of its rail in the human backups
## (sra_human_v3_*; the attempt of 03_per_run/05_summarize_scan):
## * the unique and multi-mapping read counts of the same junction in its
##   STAR junction file (sjout.zst)
## * the number of input reads and of uniquely mapped reads in its STAR log
##   (align.log) (the first ones, since some logs have 2 STAR runs)
## so the published count can be compared with STAR's own count and with
## the number of reads of the sample.
##
## Results, in processed-data/human/02_junctions/06_check_large_counts/:
## * large_counts.tsv: one row per flagged count.
## * summary.tsv: how many of them equal STAR's unique + multi count, are
##   larger than the sample's input reads, or have no per-run files.
##
## Usage: sbatch 06_check_large_counts.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
FLAGS="${MAINDIR}/processed-data/human/02_junctions/03_scan_merged_table/flags.tsv.gz"
ATTEMPTS="${MAINDIR}/processed-data/human/03_per_run/05_summarize_scan/attempts.tsv.gz"
OUTDIR="${MAINDIR}/processed-data/human/02_junctions/06_check_large_counts"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "${OUTDIR}/tmp_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT
export TMP

## Flagged counts: type, id, chr, start, end, strand, rail, count
zcat "${FLAGS}" | awk -F'\t' -v OFS='\t' '$1 == "LARGE" { print $7, $2, $3, $4, $5, $6, $8 > (ENVIRON["TMP"] "/flags." $7) }'
ls "${TMP}" | grep '^flags\.' | sed 's/^flags\.//' | sort -u > "${TMP}/rails.txt.tmp"
mv "${TMP}/rails.txt.tmp" "${TMP}/rails.txt"
echo "Rails with large counts: $(wc -l < "${TMP}/rails.txt")"

## The complete attempt of each of these rails
zcat "${ATTEMPTS}" | awk -F'\t' -v OFS='\t' '
    NR == FNR { keep[$1] = 1; next }
    FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    ($(col["rail_id"]) in keep) && $(col["status"]) == "complete" && !seen[$(col["rail_id"])]++ {
        print $(col["rail_id"]), $(col["project"]), $(col["run"]), $(col["backup_dir"]) "/" $(col["attempt"])
    }' "${TMP}/rails.txt" - > "${TMP}/runs.tsv"
echo "Rails with a complete attempt: $(wc -l < "${TMP}/runs.tsv")"

check_rail() {
    local rail=$1 project=$2 run=$3 dir=$4
    local prefix="${dir}/${run}!${project}!hg38!sra"
    local input unique
    input=$(awk -F'|' '/Number of input reads/ { gsub(/[ \t]/, "", $2); print $2; exit }' "${prefix}.align.log")
    unique=$(awk -F'|' '/Uniquely mapped reads number/ { gsub(/[ \t]/, "", $2); print $2; exit }' "${prefix}.align.log")
    zstd -dc "${prefix}.sjout.zst" | awk -F'\t' -v OFS='\t' -v project="${project}" -v run="${run}" -v input="${input}" -v unique="${unique}" '
        NR == FNR { key = $3 SUBSEP $4 SUBSEP $5; want[key] = $0; next }
        { key = $1 SUBSEP $2 SUBSEP $3; if (key in want) { found[key] = $7 OFS $8 } }
        END { for (k in want) print want[k], project, run, (k in found ? found[k] : "NA" OFS "NA"), input, unique }
    ' "${TMP}/flags.${rail}" - > "${TMP}/out.${rail}"
}
export -f check_rail

parallel -j "${SLURM_CPUS_PER_TASK:-4}" --colsep '\t' check_rail {1} {2} {3} {4} :::: "${TMP}/runs.tsv"

{
    echo -e "rail_id\tjunction_id\tchromosome\tstart\tend\tstrand\tcount\tproject\trun\tsjout_unique\tsjout_multi\tinput_reads\tuniquely_mapped_reads"
    cat "${TMP}"/out.* 2> /dev/null
    ## Flagged counts of rails without a complete attempt
    awk -F'\t' 'NR == FNR { ok[$1] = 1; next } !($1 in ok)' "${TMP}/runs.tsv" <(cat "${TMP}"/flags.*) |
        awk -F'\t' -v OFS='\t' '{ print $0, "NA", "NA", "NA", "NA", "NA", "NA" }'
} > "${OUTDIR}/large_counts.tsv"

awk -F'\t' -v OFS='\t' 'NR > 1 {
    n++
    if ($10 == "NA" && $8 == "NA") { nofiles++; next }
    if ($10 == "NA") { notfound++; next }
    if ($7 == $10 + $11) eq_um++
    else if ($7 == $10) eq_u++
    else other++
    if ($12 != "" && $7 + 0 > $12 + 0) over_input++
}
END {
    print "type", "n"
    print "large_counts", n
    print "no_per_run_files", nofiles + 0
    print "junction_not_in_sjout", notfound + 0
    print "count_equals_unique_plus_multi", eq_um + 0
    print "count_equals_unique", eq_u + 0
    print "count_differs", other + 0
    print "count_above_input_reads", over_input + 0
}' "${OUTDIR}/large_counts.tsv" > "${OUTDIR}/summary.tsv"
cat "${OUTDIR}/summary.tsv"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
