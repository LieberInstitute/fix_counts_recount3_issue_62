#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=03_unifier_chrM
#SBATCH -t 0-06:00:00
#SBATCH -o logs/03_unifier_chrM.txt
#SBATCH -e logs/03_unifier_chrM.txt
#SBATCH --mail-type=ALL

## The chrM rows of the 2020 unifier exon table of SRA tranche 4
## (srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz, 57 GB, local), to find
## where the published exon sums of 15,472 tranche 4 samples come from
## (02_compare_chrM.R). The table has no header: exon names, chromosome,
## 0-based start, end, length, strand, then one column per sample (32,095).
## chrM comes after chr9, so the whole file is read up to the end of chrM
## (about 35 minutes).
##
## Result: processed-data/human/04_chrM/03_unifier_chrM/rejoined.4.chrM.tsv.gz
##
## Usage: sbatch 03_unifier_chrM.sh
## (first run as ~/lc_rejoin4.sh, job 38409125, on 2026-12-17)

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
RECOUNT3=$(readlink -f "${MAINDIR}/raw-data/recount3")
OUTDIR="${MAINDIR}/processed-data/human/04_chrM/03_unifier_chrM"
mkdir -p "${OUTDIR}"

zcat "${RECOUNT3}/srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz" |
    awk -F'\t' '$2 == "chrM" { print; seen = 1; next } seen { exit }' |
    gzip -n > "${OUTDIR}/rejoined.4.chrM.tsv.gz"
echo "chrM rows: $(zcat "${OUTDIR}/rejoined.4.chrM.tsv.gz" | wc -l)"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
