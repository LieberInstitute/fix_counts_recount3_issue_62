#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=2G
#SBATCH --job-name=01_scan_sjout
#SBATCH -c 1
#SBATCH -t 0-12:00:00
#SBATCH --array=1-400%160
#SBATCH -o logs/01_scan_sjout.%a.txt
#SBATCH -e logs/01_scan_sjout.%a.txt

## Scans the STAR junction file (sjout) of every human and mouse sample with files at
## JHPCE. code/mouse/05_junctions/02_scan_sjout.sh only read those of the 1,843 projects
## of issue 62. Junction files cut short in 2020 are why some samples have incomplete
## junction counts. 02_compare_junctions.py compares the results with recount_qc.
##
## Runs realigned in this repository use their new files, except that the published
## counts of the ones realigned only because of a damaged BigWig file do not change.
##
## Writes processed-data/final_checks/01_scan_sjout/<task>.tsv (not in git)
## Usage: sbatch 01_scan_sjout.sh

set -e -o pipefail
date
echo "Node name: ${HOSTNAME}"
MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/final_checks/01_scan_sjout"
REFS=/dcs04/hansen/data/recount3/monorail-external
mkdir -p "${OUTDIR}"
out="${OUTDIR}/${SLURM_ARRAY_TASK_ID}.tsv"
[[ -e "${out}" ]] && { echo "Already done"; exit 0; }
TMP=$(mktemp -d "${OUTDIR}/tmp.${SLURM_ARRAY_TASK_ID}.XXXXXX")
gcc -O2 -o "${TMP}/scan" scan_sjout.c
for organism in human mouse; do
    if [[ ${organism} == human ]]; then ref=hg38; n_main=25; else ref=grcm38; n_main=22; fi
    zcat "${MAINDIR}/processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz" |
        awk -F'\t' -v OFS='\t' -v o="${organism}" -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS:-400}" '
            $1 == o && $6 != "download" && ++i % n == t % n { print $1, $2, $3, $7, $5 }' |
        "${TMP}/scan" "${REFS}/${ref}/star_idx/chrName.txt" "${n_main}"
done > "${TMP}/out"
mv "${TMP}/out" "${out}"
find "${TMP}" -delete
cut -f 5 "${out}" | sort | uniq -c
date
