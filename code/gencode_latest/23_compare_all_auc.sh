#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=23_compare_all_auc
#SBATCH -c 4
#SBATCH -t 0-04:00:00
#SBATCH -o logs/23_compare_all_auc.txt
#SBATCH -e logs/23_compare_all_auc.txt

## Runs 23_compare_all_auc.R after 21_all_auc.sh and 22_get_recount_qc.sh.
## Usage: sbatch --dependency=afterany:<job of 21_all_auc.sh> 23_compare_all_auc.sh

set -e -o pipefail
date
module load conda_R/4.6
Rscript 23_compare_all_auc.R
date
