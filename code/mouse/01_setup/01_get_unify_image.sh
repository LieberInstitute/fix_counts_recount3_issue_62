#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=10G
#SBATCH --job-name=01_get_unify_image
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o logs/01_get_unify_image.txt
#SBATCH -e logs/01_get_unify_image.txt
#SBATCH --mail-type=ALL

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load Singularity. We use 3.11.4 since the default (4.5.1) needs --userns
## to run images at JHPCE.
module load singularity/3.11.4

## List current modules for reproducibility
module list

## Download the recount-unify (Monorail unifier) image and the runner script
## that goes with it. Both are pinned so we can reproduce this project later.
##
## Image: quay.io/broadsword/recount-unify version 1.1.1 (2022-10-05), the
## latest stable tag. It includes the 2022-02-19 gene order and rejoin fixes,
## see https://github.com/langmead-lab/monorail-external/tree/master/fixes.
## The "latest" tag on quay.io still points to 1.0.9, so we use the digest.
UNIFY_VERSION="1.1.1"
UNIFY_DIGEST="sha256:77629bce33301768f67a361ff562739951e7e6340344dc37ca4d005ecec9bc4d"
## Latest https://github.com/langmead-lab/monorail-external commit as of
## 2026-12-14
MONORAIL_EXTERNAL_COMMIT="318c3d6f3aab92cb0b3325625e563aa034e51706"

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image"
mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

## Keep the Singularity cache off our home directory, which has a small quota
export SINGULARITY_CACHEDIR=$(mktemp -d "/tmp/${USER}_singularity_cache_XXXXXX")
export APPTAINER_CACHEDIR="${SINGULARITY_CACHEDIR}"
trap 'rm -rf "${SINGULARITY_CACHEDIR}"' EXIT

if [[ ! -s "recount-unify_${UNIFY_VERSION}.sif" ]]; then
    singularity pull "recount-unify_${UNIFY_VERSION}.sif" \
        "docker://quay.io/broadsword/recount-unify@${UNIFY_DIGEST}"
fi
echo "quay.io/broadsword/recount-unify:${UNIFY_VERSION}@${UNIFY_DIGEST}" > "recount-unify_${UNIFY_VERSION}.source.txt"

## Runner script for the unifier
curl -sSfL -o run_recount_unify.sh \
    "https://raw.githubusercontent.com/langmead-lab/monorail-external/${MONORAIL_EXTERNAL_COMMIT}/singularity/run_recount_unify.sh"
echo "https://github.com/langmead-lab/monorail-external/blob/${MONORAIL_EXTERNAL_COMMIT}/singularity/run_recount_unify.sh" > run_recount_unify.source.txt

## Quick check that the image works
singularity exec "recount-unify_${UNIFY_VERSION}.sif" ls /recount-unify
md5sum "recount-unify_${UNIFY_VERSION}.sif" run_recount_unify.sh
ls -lh

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
