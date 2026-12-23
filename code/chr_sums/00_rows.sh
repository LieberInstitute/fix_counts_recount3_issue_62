#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=20G
#SBATCH --job-name=00_rows
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH --array=1-2
#SBATCH -o logs/00_rows.%a.txt
#SBATCH -e logs/00_rows.%a.txt

## The inputs of chr_sums.c for each organism: see 00_rows.R.
##
## Usage: sbatch 00_rows.sh

set -e
echo "**** Job starts ****"
date
module load conda_R/4.6
organisms=(human mouse)
Rscript 00_rows.R "${organisms[SLURM_ARRAY_TASK_ID - 1]}"
echo "**** Job ends ****"
date
