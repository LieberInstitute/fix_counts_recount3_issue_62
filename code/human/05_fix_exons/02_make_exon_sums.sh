#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=48G
#SBATCH --job-name=02_make_exon_sums
#SBATCH -c 4
#SBATCH -t 2-00:00:00
#SBATCH -o logs/02_make_exon_sums.%a.txt
#SBATCH -e logs/02_make_exon_sums.%a.txt
#SBATCH --mail-type=ALL

## Runs 02_make_exon_sums.R for every 20th of the 467 tranche 4 projects with
## affected samples (the projects of 01_split_rejoined4/columns.*.tsv), from
## the largest to the smallest. Each project's log goes to
## logs/02_make_exon_sums/<project>.txt.
##
## Usage: sbatch --array=1-20 02_make_exon_sums.sh (or, for some projects,
## sbatch --array=21-24 --export=ALL,PROJECTS="SRP026454 SRP150244" 02_make_exon_sums.sh)

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

module load conda_R/4.6
MAINDIR=$(git rev-parse --show-toplevel)
N_TASKS=${SLURM_ARRAY_TASK_COUNT:-20}
mkdir -p logs/02_make_exon_sums

## Projects by number of samples, largest first, dealt out to the tasks
## (or only those in PROJECTS). A project split again by a later run of
## 01_split_rejoined4.sh is in 2 columns.*.tsv files, so samples are counted
## once.
T=$((SLURM_ARRAY_TASK_ID - ${SLURM_ARRAY_TASK_MIN:-1} + 1))
cut -f1,2 "${MAINDIR}"/processed-data/human/05_fix_exons/01_split_rejoined4/columns.[0-9]*.tsv | sort -u | cut -f1 | uniq -c | sort -k1,1nr -k2,2 |
    awk -v p="${PROJECTS}" 'BEGIN { k = split(p, a, " "); for (i = 1; i <= k; i++) keep[a[i]] = 1 } p == "" || $2 in keep' |
    awk -v t="${T}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1 { print $2 }' > "logs/02_make_exon_sums/projects.${SLURM_ARRAY_TASK_ID}.txt"

while read -r project; do
    if Rscript 02_make_exon_sums.R "${project}" > "logs/02_make_exon_sums/${project}.txt" 2>&1; then
        echo -e "${project}\tok"
    else
        echo -e "${project}\tfailed"
    fi
done < "logs/02_make_exon_sums/projects.${SLURM_ARRAY_TASK_ID}.txt"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
