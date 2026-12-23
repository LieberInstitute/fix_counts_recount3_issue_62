#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=2G
#SBATCH --job-name=03_per_run
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH --array=1-200%80
#SBATCH -o logs/03_per_run.%x.%a.txt
#SBATCH -e logs/03_per_run.%x.%a.txt

## What the sums by chromosome of 02_published.sh should be, from the
## all.exon_bw_count.zst file of each sample at JHPCE (chr_sums.c).
##
## The sets are mouse (the 416,859 samples with a folder at JHPCE), other (GTEx and
## TCGA), human (the SRA samples of 2020) and pilot (those of the pilot).
##
## Writes, in processed-data/chr_sums/03_per_run (not in git),
## <set>.<task>.tsv.gz: project, sample, status, exon sums and gene sums of each
## group of <organism>.groups.tsv.
##
## Usage: sbatch -J <set> 03_per_run.sh <set> <organism>

set -e -o pipefail

echo "**** Job starts ****"
date
echo "Node name: ${HOSTNAME}"

SET=$1
organism=$2
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/chr_sums"
OUTDIR="${D}/03_per_run"
mkdir -p "${OUTDIR}"
out="${OUTDIR}/${SET}.${organism}.${SLURM_ARRAY_TASK_ID}.tsv.gz"
[[ -e "${out}" ]] && { echo "Already done"; exit 0; }
bin=$(mktemp "${OUTDIR}/bin.XXXXXX")
gcc -O2 -o "${bin}" chr_sums.c
## The expected sums of the 2020 unifier tables (05_human_tables.sh) are not those of
## the published G026 files
pieces="${D}/00_rows/${organism}.pieces.tsv"
[[ "${SET}" == "human" ]] && pieces="${D}/00_rows/human.table_pieces.tsv"
n_groups=$(($(wc -l < "${D}/00_rows/${organism}.groups.tsv") - 1))

zcat "${MAINDIR}/processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz" |
    awk -F'\t' -v OFS='\t' -v set="${SET}" -v o="${organism}" -v t="${SLURM_ARRAY_TASK_ID}" -v n="${SLURM_ARRAY_TASK_MAX}" '
        NR == FNR { pilot[$1 FS $2 FS $3] = 1; next }
        $1 != o || $6 == "download" { next }
        set == "pilot" && !(($1 FS $2 FS $3) in pilot) { next }
        set == "other" && $2 == "sra" { next }
        set == "human" && $2 != "sra" { next }
        ++i % n == t % n { print $3, $7, $5 }' "${D}/01_list_files/pilot.tsv" - |
    "${bin}" per_run "${pieces}" "${n_groups}" | gzip > "${out}.tmp"
mv "${out}.tmp" "${out}"
find "${bin}" -delete
echo "Samples by status:"
zcat "${out}" | cut -f 3 | sort | uniq -c

echo "**** Job ends ****"
date
