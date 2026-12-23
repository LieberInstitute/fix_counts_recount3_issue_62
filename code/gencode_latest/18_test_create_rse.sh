#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=18_test_create_rse
#SBATCH -c 2
#SBATCH -t 0-04:00:00
#SBATCH -o logs/18_test_create_rse.txt
#SBATCH -e logs/18_test_create_rse.txt

## See 18_test_create_rse.R. Usage: sbatch 18_test_create_rse.sh

set -e

echo "**** Job starts ****"
date

module load conda_R/4.6
Rscript 18_test_create_rse.R

echo "**** Job ends ****"
date
