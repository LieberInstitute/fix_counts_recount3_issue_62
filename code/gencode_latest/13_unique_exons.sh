#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=13_unique_exons
#SBATCH -c 4
#SBATCH -t 0-04:00:00
#SBATCH --array=1-2
#SBATCH -o logs/13_unique_exons.%a.txt
#SBATCH -e logs/13_unique_exons.%a.txt

## gencode_latest_counts_plan.md, steps 1.3 and 1.4: writes the GTF files with
## unique exons of G050, R202611 (human) and M025 (mouse), and the disjoint
## exons to sum the BigWig files over (see 13_unique_exons.R).
##
## Usage: sbatch 13_unique_exons.sh

set -e

echo "**** Job starts ****"
date

ORGANISMS=(human mouse)
module load conda_R/4.6
Rscript 13_unique_exons.R "${ORGANISMS[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "**** Job ends ****"
date
