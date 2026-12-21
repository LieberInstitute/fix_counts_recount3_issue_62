#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=01_split_rejoined4
#SBATCH -c 4
#SBATCH -t 0-12:00:00
#SBATCH -o logs/01_split_rejoined4.%a.txt
#SBATCH -e logs/01_split_rejoined4.%a.txt
#SBATCH --mail-type=ALL

## Phase 2 of human_plan.md: the exon sums of 15,472 samples in 467 tranche 4
## SRA projects have the values of the next sample of the 2020 unifier table
## (code/human/04_chrM/04_tranche4_shift.R), whose own values are right. This
## takes, from that table (srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz,
## read in full), each sample's own column (col_rebuilt of
## processed-data/human/05_fix_exons/04_match_candidates/columns.tsv.gz), so
## 02_make_exon_sums.R can write the exon files of the 6 annotations.
##
## Writes processed-data/human/05_fix_exons/01_split_rejoined4/<project>.tsv.gz
## (not in git): one row per row of the unifier table, with its exon id
## (chromosome|start_1base|end_1base|strand, as in the published files) and
## one column per sample of the project (all its samples, affected or not).
##
## Each array task reads the unifier table once and writes every Nth project
## with at least 1 affected sample.
##
## Usage: sbatch --array=1-8 01_split_rejoined4.sh (or, to test on some
## projects, sbatch --array=1 --export=ALL,PROJECTS="SRP026454 SRP150244" 01_split_rejoined4.sh)

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
## The columns of 04_tranche4_shift, with the uncertain ones resolved by
## 04_match_candidates.R
COLUMNS="${MAINDIR}/processed-data/human/05_fix_exons/04_match_candidates/columns.tsv.gz"
UNIFIER="${MAINDIR}/raw-data/recount3/srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz"
OUTDIR="${MAINDIR}/processed-data/human/05_fix_exons/01_split_rejoined4"
N_TASKS=${SLURM_ARRAY_TASK_COUNT:-8}
mkdir -p "${OUTDIR}"

## Projects of this task, and their samples' columns
zcat "${COLUMNS}" | awk -F'\t' -v OFS='\t' -v p="${PROJECTS}" -v task="${SLURM_ARRAY_TASK_ID}" -v n_tasks="${N_TASKS}" '
    BEGIN { if (p != "") { k = split(p, a, " "); for (i = 1; i <= k; i++) keep[a[i]] = 1 } }
    NR == 1 { next }
    { proj[NR] = $1; line[NR] = $0; if ($3 == "differ") affected[$1] = 1 }
    END {
        for (i in proj) if (proj[i] in affected) all[proj[i]] = 1
        m = 0
        n = asorti(all, sorted)
        for (i = 1; i <= n; i++) {
            if (p != "") { if (sorted[i] in keep) mine[sorted[i]] = 1 }
            else if ((i - 1) % n_tasks == task - 1) mine[sorted[i]] = 1
        }
        for (i = 2; i <= NR; i++) if (proj[i] in mine) print line[i]
    }' > "${OUTDIR}/columns.${SLURM_ARRAY_TASK_ID}.tsv"
echo "Projects: $(cut -f1 "${OUTDIR}/columns.${SLURM_ARRAY_TASK_ID}.tsv" | sort -u | wc -l), samples: $(wc -l < "${OUTDIR}/columns.${SLURM_ARRAY_TASK_ID}.tsv")"

pigz -dc -p 2 "${UNIFIER}" | gawk -F'\t' -v OFS='\t' -v outdir="${OUTDIR}" -v cols="${OUTDIR}/columns.${SLURM_ARRAY_TASK_ID}.tsv" '
    BEGIN {
        while ((getline l < cols) > 0) {
            split(l, a, "\t")
            p = a[1]
            if (!(p in nsamp)) { np++; plist[np] = p; header[p] = "chromosome|start_1base|end_1base|strand" }
            nsamp[p]++
            field[p, nsamp[p]] = a[4] + 6 ## the sample columns start at field 7
            header[p] = header[p] "\t" a[2]
        }
        for (i = 1; i <= np; i++) {
            p = plist[i]
            out[p] = "gzip -1 > " outdir "/" p ".tsv.gz"
            print header[p] | out[p]
        }
    }
    {
        id = $2 "|" ($3 + 1) "|" $4 "|" $6
        for (i = 1; i <= np; i++) {
            p = plist[i]
            s = id
            for (j = 1; j <= nsamp[p]; j++) s = s "\t" $(field[p, j])
            print s | out[p]
        }
        rows++
    }
    END {
        for (i = 1; i <= np; i++) close(out[plist[i]])
        print "Rows: " rows, "fields in the last row: " NF > "/dev/stderr"
    }'

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.2.5
