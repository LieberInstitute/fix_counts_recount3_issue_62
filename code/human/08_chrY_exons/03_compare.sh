#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=03_compare
#SBATCH -c 4
#SBATCH -t 0-06:00:00
#SBATCH --array=0-9
#SBATCH -o logs/03_compare.%a.txt
#SBATCH -e logs/03_compare.%a.txt

## See 03_compare.R. Usage: sbatch 03_compare.sh, after 01_table_rows.sh and
## 02_per_run_rows.sh

set -e

echo "**** Job starts ****"
date

module load conda_R/4.6
Rscript 03_compare.R "${SLURM_ARRAY_TASK_ID}"

echo "**** Job ends ****"
date
