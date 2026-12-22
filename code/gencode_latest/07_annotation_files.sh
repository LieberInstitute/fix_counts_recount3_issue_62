#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=07_annotation_files
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH --array=1-5
#SBATCH -o logs/07_annotation_files.%a.txt
#SBATCH -e logs/07_annotation_files.%a.txt

## gencode_latest_counts_plan.md, steps 1.3 and 1.4: checks the BED files,
## compares the annotations, and writes the recount3 GTF files of G050 and M025
## (see 07_annotation_files.R).
##
## Usage: sbatch 07_annotation_files.sh

set -e

echo "**** Job starts ****"
date

ANNOTATIONS=(gencode.v26.chr_patch_hapl_scaff gencode.v50.chr_patch_hapl_scaff gencode.v50.primary_assembly gencode.vM23.primary_assembly gencode.vM25.primary_assembly)
module load conda_R/4.6
Rscript 07_annotation_files.R "${ANNOTATIONS[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "**** Job ends ****"
date
