#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=01_sync_junctions
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o logs/01_sync_junctions.%a.txt
#SBATCH -e logs/01_sync_junctions.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-28%5

## One project of processed-data/mouse/05_junctions/00_make_project_list/projects_junctions.txt
## per array task, once 02_unify/01_unify.sh has run on it with WITH_JUNCTIONS=1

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

MAINDIR=$(git rev-parse --show-toplevel)
## By default the list of 00_make_project_list.sh; PROJECTS_FILE (a full
## path) changes it
PROJECTS_FILE="${PROJECTS_FILE:-${MAINDIR}/processed-data/mouse/05_junctions/00_make_project_list/projects_junctions.txt}"
PROJECT=$(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i' "${PROJECTS_FILE}")

Rscript 01_sync_junctions.R "${PROJECT}"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
