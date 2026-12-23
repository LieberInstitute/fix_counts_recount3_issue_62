#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=16_count_projects
#SBATCH -c 8
#SBATCH -t 1-00:00:00
#SBATCH -o logs/16_count_projects.%x.%a.txt
#SBATCH -e logs/16_count_projects.%x.%a.txt

## gencode_latest_counts_plan.md, phase 2: counts of the pilot projects of
## 15_list_samples.sh, 1 per array task, with 16_count_project.R. The argument
## is new (G050 and R202611, or M025) or old (G026 or M023, to compare with the
## published counts). Projects that are already done are skipped.
##
## Usage: sbatch --array=1-46%20 -J pilot_old 16_count_projects.sh old
##        sbatch --array=1-46%20 -J pilot_new 16_count_projects.sh new

set -e -o pipefail

echo "**** Job starts ****"
date
hostname

KIND=$1
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
OUTDIR="${D}/16_count_projects/${KIND}"
IFS=$'\t' read -r organism source project n reason < <(awk -v i="${SLURM_ARRAY_TASK_ID}" 'NR == i + 1' "${D}/15_list_samples/pilot.tsv")
[[ -n "${project}" ]] || { echo "No project for this task"; exit 1; }
echo "${organism} ${source} ${project}: ${n} samples (${reason})"
if [[ -f "${OUTDIR}/checks/${organism}.${source}.${project}.tsv" ]]; then echo "Already done"; exit 0; fi

## Temporary files go to the project disk, since /tmp was full in a node
export TMPDIR="${D}/16_count_projects/tmp/${SLURM_JOB_ID}"
mkdir -p "${TMPDIR}"
trap 'find "${TMPDIR}" -delete' EXIT

module load singularity/3.11.4
module load conda_R/4.6
Rscript 16_count_project.R "${KIND}_${organism}" "${organism}" "${source}" "${project}" "${OUTDIR}"

echo "**** Job ends ****"
date
