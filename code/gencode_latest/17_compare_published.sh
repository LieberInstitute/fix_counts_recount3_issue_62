#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=20G
#SBATCH --job-name=17_compare_published
#SBATCH -c 4
#SBATCH -t 0-04:00:00
#SBATCH -o logs/17_compare_published.%a.txt
#SBATCH -e logs/17_compare_published.%a.txt

## gencode_latest_counts_plan.md, step 2.1: compares the counts of each pilot
## project with the published ones (see 17_compare_published.R).
##
## Usage: sbatch --array=1-46 17_compare_published.sh, after
## 17_get_published.sh and 16_count_projects.sh old

set -e -o pipefail

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
IFS=$'\t' read -r organism source project n reason < <(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i + 1' "${MAINDIR}/processed-data/gencode_latest/15_list_samples/pilot.tsv")
echo "${organism} ${source} ${project}: ${n} samples (${reason})"
module load conda_R/4.6
Rscript 17_compare_published.R "${organism}" "${source}" "${project}"

echo "**** Job ends ****"
date
