#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=02_per_run_rows
#SBATCH -c 8
#SBATCH -t 1-00:00:00
#SBATCH --array=0-9
#SBATCH -o logs/02_per_run_rows.%a.txt
#SBATCH -e logs/02_per_run_rows.%a.txt

## The same rows as 01_table_rows.sh, from the per-run all.exon_bw_count.zst
## file of every SRA human sample of each tranche.
##
## Writes, in processed-data/human/08_chrY_exons/02_per_run_rows (not in git):
## * pieces.tsv: chr, start (0-based) and end of the disjoint exons
## * <tranche>.tsv.gz: project, run, and the sums of the disjoint exons,
##   separated by commas. Samples whose files do not have them all have NA.
##
## Usage: sbatch 02_per_run_rows.sh

set -e -o pipefail
export LC_ALL=C

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/human/08_chrY_exons/02_per_run_rows"
LIST="${MAINDIR}/processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz"
t=${SLURM_ARRAY_TASK_ID}
mkdir -p "${OUTDIR}"

rows() { zstd -dcq "$1" 2> /dev/null | grep -P '^chr[MY]\t' | awk -F'\t' '$1 == "chrM" || $2 >= 20000000'; }
get_run() {
    local f sums
    f=$(find "$3" -maxdepth 1 -name "*.all.exon_bw_count.zst" | head -n 1)
    sums=$(rows "${f}" | cut -f 4 | paste -s -d,) || true
    [[ $(tr -cd , <<< "${sums}" | wc -c) == $((N_PIECES - 1)) ]] || sums="NA"
    printf '%s\t%s\t%s\n' "$1" "$2" "${sums}"
}
export -f rows get_run

zcat "${LIST}" | awk -F'\t' -v OFS='\t' -v t="sra_human_v3_${t}/" '$1 == "human" && $2 == "sra" && $6 == "backup" && index($5, t) { print $3, $4, $5 }' > "${OUTDIR}/${t}.list"
wc -l "${OUTDIR}/${t}.list"
## The coordinates are the same in every complete file
first=$(find "$(awk -F'\t' '$1 == "SRP101669" { print $3; exit }' <(zcat "${LIST}" | cut -f 3-5))" -maxdepth 1 -name "*.all.exon_bw_count.zst")
rows "${first}" | cut -f 1-3 > "${OUTDIR}/pieces.${t}.tsv"
N_PIECES=$(wc -l < "${OUTDIR}/pieces.${t}.tsv")
export N_PIECES
echo "${N_PIECES} disjoint exons"
tr '\t' '\n' < "${OUTDIR}/${t}.list" | xargs -d '\n' -n 3 -P "${SLURM_CPUS_PER_TASK}" bash -c 'get_run "$@"' _ |
    pigz -p 2 > "${OUTDIR}/${t}.tsv.gz.tmp"
mv "${OUTDIR}/${t}.tsv.gz.tmp" "${OUTDIR}/${t}.tsv.gz"
zcat "${OUTDIR}/${t}.tsv.gz" | awk -F'\t' '{ n++; if ($3 == "NA") na++ } END { print n, "samples,", na + 0, "without all the rows" }'

echo "**** Job ends ****"
date
