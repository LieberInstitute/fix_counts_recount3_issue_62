#!/bin/bash

## List the runs whose STAR junction file (sjout) in the backups is cut off,
## from ../05_junctions/03_check_sjout_ends.sh, to realign them with
## 04_realign_runs.sh (RUNS_FILE=.../08_list_cut_sjout/runs.tsv). Their gene
## and exon sums are complete, but their published junction counts are not.
## A file is cut off if it ends before chrY (in chr1 to chrX, in the
## chromosome order of the STAR index) and bamcount saw more than 100 reads
## with junctions in later chromosomes from chr1 to chrM. The files that end
## in chrY are not cut off: the reads after them are in chrM or in unplaced
## contigs, which STAR filters out. Run it interactively from this
## directory (it is quick): bash 08_list_cut_sjout.sh
## Output: processed-data/mouse/06_realign/08_list_cut_sjout/runs.tsv (project,
## run, reason)
set -e

MAINDIR=$(git rev-parse --show-toplevel)
ENDS="${MAINDIR}/processed-data/mouse/05_junctions/03_check_sjout_ends"
CHRNAMES=/dcs04/hansen/data/recount3/monorail-external/grcm38/star_idx/chrName.txt
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/08_list_cut_sjout"
mkdir -p "${OUTDIR}"

echo -e "project\trun\treason" > "${OUTDIR}/runs.tsv"
awk -F'\t' 'NR == FNR { if (FNR <= 20) early[$1] = 1; next }
    FNR > 1 && ($4 in early) && $8 > 100 {
        print $1 "\t" $2 "\tsjout cut off in " $4 " (" $5 " lines); bamcount_jx has " $8 " reads with junctions in later chromosomes from chr1 to chrM"
    }' "${CHRNAMES}" "${ENDS}"/sjout_ends.*.tsv | sort -u >> "${OUTDIR}/runs.tsv"
echo "Runs: $(($(wc -l < "${OUTDIR}/runs.tsv") - 1))"
cat "${OUTDIR}/runs.tsv"
