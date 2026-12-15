#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=20G
#SBATCH --job-name=01_published_vs_new
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/01_published_vs_new.txt
#SBATCH -e logs/01_published_vs_new.txt
#SBATCH --mail-type=ALL

## Needs the SRP170963 files from ../03_sync/01_sync_to_recount3.sh

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load the R module
module load conda_R/4.6

## List current modules for reproducibility
module list

## Edit with your job command
Rscript 01_published_vs_new.R

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
