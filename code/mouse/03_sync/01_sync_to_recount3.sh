#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=16G
#SBATCH --job-name=01_sync_to_recount3
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o logs/01_sync_to_recount3.%a.txt
#SBATCH -e logs/01_sync_to_recount3.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-1%1

## Uses the same list of projects as ../02_unify/01_unify.sh. Submit it with
## the same --array and PROJECTS_FILE values, or let ../run_all.sh do it with
## --dependency=aftercorr so task i starts once 01_unify.sh task i is done.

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
## A file name in processed-data/mouse/02_unify/00_make_project_lists, or a full path
PROJECTS_FILE="${PROJECTS_FILE:-projects_test.txt}"
if [[ "${PROJECTS_FILE}" != /* ]]; then
    PROJECTS_FILE="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists/${PROJECTS_FILE}"
fi
PROJECT=$(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i' "${PROJECTS_FILE}")

## Edit with your job command
Rscript 01_sync_to_recount3.R "${PROJECT}"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
