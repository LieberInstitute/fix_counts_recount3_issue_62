#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=06_weights
#SBATCH -c 8
#SBATCH -t 0-01:00:00
#SBATCH -o logs/06_weights.txt
#SBATCH -e logs/06_weights.txt

## The weights of fingerprint.c, from the maps of code/chr_sums/10_row_maps.R and
## 16_gene_maps.R. Usage: sbatch 06_weights.sh
set -e -o pipefail
date
module load conda_R/4.6
mkdir -p "$(git rev-parse --show-toplevel)/processed-data/final_checks/06_weights"
Rscript 06_weights.R
/usr/bin/python3 06_weights.py
date
