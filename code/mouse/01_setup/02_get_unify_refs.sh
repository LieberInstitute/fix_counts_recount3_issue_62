#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=10G
#SBATCH --job-name=02_get_unify_refs
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o logs/02_get_unify_refs.txt
#SBATCH -e logs/02_get_unify_refs.txt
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

## List current modules for reproducibility
module list

## Download the mouse (GRCm38, Gencode M23) reference files the unifier needs.
## The files at /dcs04/hansen/data/recount3/monorail-external/grcm38_unify are
## from June 2020: they predate unifier 1.0.4 and lack the files that 1.1.0
## added (exon bitmasks, gene order files), so we download a fresh set with the
## official get_unify_refs.sh script. It creates the grcm38_unify and grcm38
## directories in the current directory.
MONORAIL_EXTERNAL_COMMIT="318c3d6f3aab92cb0b3325625e563aa034e51706"

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/mouse/01_setup/02_get_unify_refs"
mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

curl -sSfL -o get_unify_refs.sh \
    "https://raw.githubusercontent.com/langmead-lab/monorail-external/${MONORAIL_EXTERNAL_COMMIT}/get_unify_refs.sh"
echo "https://github.com/langmead-lab/monorail-external/blob/${MONORAIL_EXTERNAL_COMMIT}/get_unify_refs.sh" > get_unify_refs.source.txt

bash -x get_unify_refs.sh grcm38

## Remove the downloaded tar balls, we keep their extracted contents
rm -f grcm38/fasta.tar.gz grcm38/gtf.tar.gz

ls -lh grcm38_unify grcm38
md5sum grcm38_unify/* > grcm38_unify.md5.txt

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
