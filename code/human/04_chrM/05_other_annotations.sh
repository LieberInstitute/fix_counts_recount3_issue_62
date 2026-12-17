#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=05_other_annotations
#SBATCH -t 0-02:00:00
#SBATCH -o logs/05_other_annotations.txt
#SBATCH -e logs/05_other_annotations.txt
#SBATCH --mail-type=ALL

## Whether the exon sums of the other 5 annotations (G029, F006, R109, ERCC,
## SIRV) of the SRA tranche 4 samples have the same shift as G026
## (04_tranche4_shift.R), with 2 small affected projects: SRP026454 (its 3
## samples are shifted) and SRP150244 (3 of its 4 samples are shifted).
## * Downloads their 10 exon_sums files (70.5 MB) to
##   processed-data/human/04_chrM/05_other_annotations/published/ (not in git)
## * Extracts the ERCC and SIRV rows of the 2020 unifier exon table of tranche
##   4, which come before chr1, to
##   processed-data/human/04_chrM/05_other_annotations/rejoined.4.spike_ins.tsv.gz
## Then 05_other_annotations.R compares them.
##
## Usage: sbatch 05_other_annotations.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
RECOUNT3=$(readlink -f "${MAINDIR}/raw-data/recount3")
PROJECTS_TSV="${MAINDIR}/processed-data/human/01_published/00_list_projects/projects.tsv"
OUTDIR="${MAINDIR}/processed-data/human/04_chrM/05_other_annotations"
mkdir -p "${OUTDIR}/published"

awk -F'\t' '$1 == "SRP026454" || $1 == "SRP150244"' "${PROJECTS_TSV}" |
    while IFS=$'\t' read -r project fs home n lo base; do
        for a in G029 F006 R109 ERCC SIRV; do
            f="${fs}.exon_sums.${project}.${a}.gz"
            curl -sSf --retry 5 --retry-delay 5 -o "${OUTDIR}/published/${f}" "${base}/exon_sums/${lo}/${project}/${f}"
            echo "${f}: $(stat -c %s "${OUTDIR}/published/${f}") bytes, $(zcat "${OUTDIR}/published/${f}" | grep -vc '^##') lines"
        done
    done

zcat "${RECOUNT3}/srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz" |
    awk -F'\t' '$2 ~ /^chr/ { exit } { print }' |
    gzip -n > "${OUTDIR}/rejoined.4.spike_ins.tsv.gz"
echo "ERCC and SIRV rows: $(zcat "${OUTDIR}/rejoined.4.spike_ins.tsv.gz" | wc -l)"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
