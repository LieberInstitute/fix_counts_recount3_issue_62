#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=2G
#SBATCH --job-name=02_junction_samples_combine
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/02_junction_samples_combine.txt
#SBATCH -e logs/02_junction_samples_combine.txt
#SBATCH --mail-type=ALL

## Collect the per-project results of 02_junction_samples.sh into
## processed-data/mouse/04_explore/02_junction_samples/{summary,missing_samples}.tsv

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
DIR="${MAINDIR}/processed-data/mouse/04_explore/02_junction_samples"
PROJECTS_FILE="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists/${PROJECTS_FILE:-projects_all.txt}"

awk 'FNR > 1 || NR == 1' "${DIR}"/per_project/*/*.summary.tsv > "${DIR}/summary.tsv"
awk 'FNR > 1 || NR == 1' "${DIR}"/per_project/*/*.missing.tsv > "${DIR}/missing_samples.tsv"

echo "Projects in the list: $(wc -l < "${PROJECTS_FILE}")"
echo "Projects checked: $(tail -n +2 "${DIR}/summary.tsv" | wc -l)"
awk -F'\t' 'NR > 1 {
        if ($9 != "") { note[$9]++; next }
        s += $2; m += $5; w += $6; wo += $7; u += $8; x += $4
        if ($6 > 0) pw++
        if ($8 > 0) pu++
    }
    END {
        print "Samples: " s
        print "Samples missing from the junction ID files: " m
        print "  with junctions in their STAR file: " w " (in " pw + 0 " projects)"
        print "  without junctions in their STAR file: " wo
        print "  STAR file not found or unreadable: " u " (in " pu + 0 " projects)"
        print "junction ID rail_ids not in the metadata: " x
        for (n in note) print "Projects with note \"" n "\": " note[n]
    }' "${DIR}/summary.tsv"
echo "Status of the missing samples:"
tail -n +2 "${DIR}/missing_samples.tsv" | cut -f4 | sort | uniq -c

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
