#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=11_test_package
#SBATCH -c 2
#SBATCH -t 0-02:00:00
#SBATCH --array=1-9
#SBATCH -o logs/11_test_package.%a.txt
#SBATCH -e logs/11_test_package.%a.txt

## See 11_test_package.R. Usage: sbatch 11_test_package.sh, after 03_build.py

set -e
date
module load conda_R/4.6
Rscript 11_test_package.R
date
