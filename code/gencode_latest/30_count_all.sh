#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=30_count_all
#SBATCH -c 8
#SBATCH -t 3-00:00:00
#SBATCH -o logs/30_count_all.%x.%a.txt
#SBATCH -e logs/30_count_all.%x.%a.txt

## gencode_latest_counts_plan.md, phase 3: gene and exon counts of G050 and R202611
## (human) or M025 (mouse) for all the projects, with 30_count_all.R. Each array
## task has the projects of a task of 29_list_tasks.sh. Projects that are already
## done are skipped, so tasks that stop can be run again.
##
## Writes processed-data/gencode_latest/30_count_all/<list> (not in git)
##
## Usage: sbatch --array=1-<tasks>%25 -J all 30_count_all.sh all
##        sbatch --array=1-<tasks> -J test 30_count_all.sh test

set -e -o pipefail
echo "**** Job starts ****"
date
hostname

LIST=$1
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
OUTDIR="${D}/30_count_all/${LIST}"
mkdir -p "${OUTDIR}/checks"

## Temporary files go to the local disk of the node if it has space (/tmp was full
## in compute-168 during the pilot)
TMPDIR="${D}/30_count_all/tmp/${LIST}.${SLURM_JOB_ID}"
if [[ $(hostname) != compute-168* && $(df --output=avail -BG /tmp | tail -1 | tr -dc 0-9) -gt 150 ]]; then
    TMPDIR="/tmp/${USER}.30_count_all.${LIST}.${SLURM_JOB_ID}"
fi
export TMPDIR
mkdir -p "${TMPDIR}"
trap 'find "${TMPDIR}" -delete' EXIT
echo "Temporary files: ${TMPDIR}"

gcc -O3 -o "${TMPDIR}/check_counts" 30_check_counts.c
module load singularity/3.11.4
module load conda_R/4.6
Rscript 30_count_all.R "${D}/29_list_tasks/${LIST}.tsv" "${SLURM_ARRAY_TASK_ID}" "${OUTDIR}"

echo "**** Job ends ****"
date
