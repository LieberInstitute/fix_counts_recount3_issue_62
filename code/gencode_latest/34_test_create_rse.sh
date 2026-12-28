#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=34_test_create_rse
#SBATCH -c 2
#SBATCH -t 0-04:00:00
#SBATCH --array=1-14
#SBATCH -o logs/34_test_create_rse.%a.txt
#SBATCH -e logs/34_test_create_rse.%a.txt

## See 34_test_create_rse.R. Usage: sbatch 34_test_create_rse.sh

set -e

echo "**** Job starts ****"
date

module load conda_R/4.6
Rscript 34_test_create_rse.R

echo "**** Job ends ****"
date
