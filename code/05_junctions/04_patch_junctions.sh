#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=60G
#SBATCH --job-name=04_patch_junctions
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o logs/04_patch_junctions.%x.txt
#SBATCH -e logs/04_patch_junctions.%x.txt
#SBATCH --mail-type=ALL

## Replace the junction counts of one published sample in the published
## junction files of a project too large for 01_sync_junctions.R, once
## 02_unify/01_unify.sh has run on that sample alone (ONLY_RUNS=<run>,
## REALIGNED=1, WITH_JUNCTIONS=1). PROJECT and RUN are given with
## sbatch --export=ALL,PROJECT=SRP150473,RUN=SRR7319229 (and OUT_DIR, a full
## path, to write the outputs elsewhere).

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Project: ${PROJECT}, run: ${RUN}"

## Load the R module
module load conda_R/4.6

## List current modules for reproducibility
module list

Rscript 04_patch_junctions.R "${PROJECT}" "${RUN}"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
