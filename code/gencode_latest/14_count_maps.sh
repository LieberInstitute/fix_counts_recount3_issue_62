#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=14_count_maps
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH --array=1-4
#SBATCH -o logs/14_count_maps.%a.txt
#SBATCH -e logs/14_count_maps.%a.txt

## gencode_latest_counts_plan.md, phase 2: see 14_count_maps.R.
## Usage: sbatch 14_count_maps.sh

set -e

echo "**** Job starts ****"
date

SETS=(new_human new_mouse old_human old_mouse)
module load conda_R/4.6
Rscript 14_count_maps.R "${SETS[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "**** Job ends ****"
date
