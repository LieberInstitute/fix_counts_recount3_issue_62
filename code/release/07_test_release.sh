#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=07_test_release
#SBATCH -c 2
#SBATCH -t 0-02:00:00
#SBATCH --array=1-10
#SBATCH -o logs/07_test_release.%a.txt
#SBATCH -e logs/07_test_release.%a.txt

## See 07_test_release.R. Usage: sbatch 07_test_release.sh, after 03_build.py

set -e
date
module load conda_R/4.6
mkdir -p "$(git rev-parse --show-toplevel)/processed-data/release/07_test_release"
Rscript 07_test_release.R
date
