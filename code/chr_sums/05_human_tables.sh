#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=05_human_tables
#SBATCH -c 2
#SBATCH -t 0-12:00:00
#SBATCH --array=0-9
#SBATCH -o logs/05_human_tables.%a.txt
#SBATCH -e logs/05_human_tables.%a.txt

## Sums by chromosome of every column of the 2020 unifier table of human exon sums
## of each tranche (chr_sums.c). The published exon files of the human SRA projects
## were made from these tables (code/human/08_chrY_exons).
##
## Writes processed-data/chr_sums/05_human_tables/<tranche>.tsv (not in git): number
## of the column, and sums of each group of human.groups.tsv.
##
## Usage: sbatch 05_human_tables.sh

set -e -o pipefail
echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
OUTDIR="${D}/05_human_tables"
t=${SLURM_ARRAY_TASK_ID}
mkdir -p "${OUTDIR}"
bin=$(mktemp "${OUTDIR}/bin.XXXXXX")
gcc -O2 -o "${bin}" chr_sums.c
n_groups=$(($(wc -l < "${D}/00_rows/human.groups.tsv") - 1))
gzip -dc "${MAINDIR}/raw-data/recount3/srav3_human_exons/all.exon_counts.rejoined.${t}.tsv.gz" |
    "${bin}" table "${D}/00_rows/human.table.tsv" "${n_groups}" > "${OUTDIR}/${t}.tsv.tmp"
mv "${OUTDIR}/${t}.tsv.tmp" "${OUTDIR}/${t}.tsv"
find "${bin}" -delete
wc -l "${OUTDIR}/${t}.tsv"
echo "**** Job ends ****"
date
