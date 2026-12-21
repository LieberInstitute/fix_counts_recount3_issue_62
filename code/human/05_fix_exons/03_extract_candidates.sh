#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=03_extract_candidates
#SBATCH -c 3
#SBATCH -t 0-12:00:00
#SBATCH -o logs/03_extract_candidates.txt
#SBATCH -e logs/03_extract_candidates.txt
#SBATCH --mail-type=ALL

## Reads, from the tranche 4 unifier exon table, the columns listed by
## 03_candidate_columns.R (the candidate columns of the samples whose column
## is uncertain, and the next ones), so 04_match_candidates.R can compare them
## with the samples' published G026 exon sums.
##
## Writes processed-data/human/05_fix_exons/03_candidate_columns/candidates.tsv.gz
## (not in git): the exon id (as in the published files) and one column per
## candidate, named by its column number.
##
## Usage: sbatch 03_extract_candidates.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
UNIFIER="${MAINDIR}/raw-data/recount3/srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz"
DIR="${MAINDIR}/processed-data/human/05_fix_exons/03_candidate_columns"

pigz -dc -p 2 "${UNIFIER}" | gawk -F'\t' -v OFS='\t' -v cols="${DIR}/candidates.txt" '
    BEGIN {
        while ((getline c < cols) > 0) { n++; field[n] = c + 6; h = h "\t" c } ## the sample columns start at field 7
        print "chromosome|start_1base|end_1base|strand" h
    }
    {
        s = $2 "|" ($3 + 1) "|" $4 "|" $6
        for (j = 1; j <= n; j++) s = s "\t" $(field[j])
        print s
    }' | gzip -1 > "${DIR}/candidates.tsv.gz"
echo "Rows: $(zcat "${DIR}/candidates.tsv.gz" | wc -l)"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
