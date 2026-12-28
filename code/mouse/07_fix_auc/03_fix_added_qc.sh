#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=03_fix_added_qc
#SBATCH -c 8
#SBATCH -t 0-02:00:00
#SBATCH -o logs/03_fix_added_qc.txt
#SBATCH -e logs/03_fix_added_qc.txt

## See 03_fix_added_qc.R. Usage: sbatch 03_fix_added_qc.sh, after 02_fix_intron_name.sh

set -e
date
module load conda_R/4.6
Rscript 03_fix_added_qc.R
date
