#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=01_table_rows
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH --array=0-9
#SBATCH -o logs/01_table_rows.%a.txt
#SBATCH -e logs/01_table_rows.%a.txt

## The pilot of gencode_latest_counts_plan.md (code/gencode_latest/
## 17_compare_published.R) found that the published exon sums at the end of
## chrY are wrong in some samples of tranche 9 of SRA human. The chrM checks of
## human_plan.md did not cover those rows.
##
## Keeps the chrM rows and the end of chrY (from base 20,000,001) of the 2020
## unifier exon table of each tranche, which the published files were made from.
##
## Writes processed-data/human/08_chrY_exons/01_table_rows/<tranche>.tsv.gz (not
## in git): the 6 columns of the table and 1 column per sample, with no header.
##
## Usage: sbatch 01_table_rows.sh

set -e -o pipefail
export LC_ALL=C

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/human/08_chrY_exons/01_table_rows"
t=${SLURM_ARRAY_TASK_ID}
mkdir -p "${OUTDIR}"
pigz -dc -p 2 "${MAINDIR}/raw-data/recount3/srav3_human_exons/all.exon_counts.rejoined.${t}.tsv.gz" |
    grep -P '^[^\t]*\tchr[MY]\t' |
    awk -F'\t' '$2 == "chrM" || $3 >= 20000000' | pigz -p 2 > "${OUTDIR}/${t}.tsv.gz.tmp"
mv "${OUTDIR}/${t}.tsv.gz.tmp" "${OUTDIR}/${t}.tsv.gz"
zcat "${OUTDIR}/${t}.tsv.gz" | awk -F'\t' '{ n[$2]++; f[NF]++ } END { for (k in n) print k, n[k], "rows"; for (k in f) print k - 6, "samples in", f[k], "rows" }'

echo "**** Job ends ****"
date
