#!/bin/bash

## Re-run all the steps of this project. Run it from the code directory on a
## JHPCE login node: bash run_all.sh
##
## By default it uses the test project list (SRP170963). To run all the
## affected projects: PROJECTS_FILE=projects_all.txt bash run_all.sh
set -e

MAINDIR=$(git rev-parse --show-toplevel)
CODEDIR="${MAINDIR}/code/mouse"
export PROJECTS_FILE="${PROJECTS_FILE:-projects_test.txt}"

## Download the recount-unify image and its reference files
cd "${CODEDIR}/01_setup"
mkdir -p logs ## Create the logs directory if it doesn't exist
id1=$(sbatch --parsable 01_get_unify_image.sh)
id2=$(sbatch --parsable 02_get_unify_refs.sh)

## Make the lists of projects (quick, no need for a job)
cd "${CODEDIR}/02_unify"
mkdir -p logs
bash 00_make_project_lists.sh
N=$(wc -l < "${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists/${PROJECTS_FILE}")

## Re-unify one project at a time (%1) to keep the IO on the shared file
## systems low
id3=$(sbatch --parsable --array=1-${N}%1 --export=ALL,PROJECTS_FILE="${PROJECTS_FILE}" \
    --dependency=afterok:${id1}:${id2} 01_unify.sh)

## Sync each project with the published recount3 files as soon as its
## 01_unify.sh task is done
cd "${CODEDIR}/03_sync"
mkdir -p logs
id4=$(sbatch --parsable --array=1-${N}%1 --export=ALL,PROJECTS_FILE="${PROJECTS_FILE}" \
    --dependency=aftercorr:${id3} 01_sync_to_recount3.sh)

## List the files to upload to the recount3 mirrors, with their md5 sums,
## once all projects are synced (whether or not some failed)
sbatch --dependency=afterany:${id4} 02_release_manifest.sh
