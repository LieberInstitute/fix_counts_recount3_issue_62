#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_scan_sjout
#SBATCH -c 1
#SBATCH -t 0-06:00:00
#SBATCH -o logs/02_scan_sjout.%a.txt
#SBATCH -e logs/02_scan_sjout.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-50

## Scan the STAR junction files (sjout) of every sample in the recount3
## mouse metadata, in the backups, for problems like the ones we found in
## runs whose junction files were remade: the sjout of SRR6378535
## (SRP126833) ends in chr1 with a glued line, from which the 2020 unifier
## published a count of 133,294,088, and the one of SRR8066677 (SRP165933)
## ends in chr17 with a glued line. 02_unify/01_unify.sh only checks the
## sjout files of the projects it unifies with WITH_JUNCTIONS=1.
##
## The files are found as 02_unify/01_unify.sh finds them: the samples of
## each project in samples_recount3.tsv (written by 01_unify.sh from the
## recount3 metadata, which is downloaded here if 01_unify.sh has not
## finished the project yet), and the finished attempt directory of each backup
## directory of the run (all of them if there are several). Each task scans
## every 50th project of projects_main.txt and projects_large.txt.
##
## For each file: whether zstd decompresses it fully, its number of lines,
## the number of malformed lines (not 9 tab separated fields with numbers in
## all but the first), the first malformed line and its line number, and the
## first and last chromosome. The malformed lines themselves go to
## malformed_lines.<task>.tsv. Results:
## processed-data/mouse/05_junctions/02_scan_sjout/sjout_scan.<task>.tsv, combined
## by 03_summarize_sjout_scan.sh.

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
LISTS="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists"
UNIFY="${MAINDIR}/processed-data/mouse/02_unify/01_unify"
## Earlier outputs of projects being re-unified with realigned runs
UNIFY_OLD="${MAINDIR}/processed-data/mouse/06_realign/06_reunify/before_realign/02_unify/01_unify"
OUTDIR="${MAINDIR}/processed-data/mouse/05_junctions/02_scan_sjout"
RECOUNT3_URL="http://duffel.rail.bio/recount3/mouse/data_sources/sra"
mkdir -p "${OUTDIR}"
N_TASKS=50

out="${OUTDIR}/sjout_scan.${SLURM_ARRAY_TASK_ID}.tsv"
bad="${OUTDIR}/malformed_lines.${SLURM_ARRAY_TASK_ID}.tsv"
echo -e "project\trun\tattempt_dir\tdecompressed_fully\tn_lines\tn_malformed\tfirst_malformed_line_number\tfirst_malformed_line\tfirst_chromosome\tlast_chromosome" > "${out}"
echo -e "project\trun\tline_number\tline" > "${bad}"

shopt -s nullglob
cat "${LISTS}/projects_main.txt" "${LISTS}/projects_large.txt" |
    awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' |
    while read -r project; do
        lo=${project: -2}
        samples="${UNIFY}/${lo}/${project}/samples_recount3.tsv"
        [[ -f "${samples}" ]] || samples="${UNIFY_OLD}/${lo}/${project}/samples_recount3.tsv"
        if [[ ! -f "${samples}" ]]; then
            samples="${OUTDIR}/.samples.${SLURM_ARRAY_TASK_ID}"
            curl -sSfL "${RECOUNT3_URL}/metadata/${lo}/${project}/sra.sra.${project}.MD.gz" |
                zcat |
                awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
                    { print $col["study"] "\t" $col["external_id"] }' > "${samples}"
        fi
        while IFS=$'\t' read -r study run; do
            dirs=("${BACKUPS}"/sra_mouse_v1_*/"${lo}/${study}/${run: -2}/${run}"/*_att*.done)
            if [[ ${#dirs[@]} -eq 0 ]]; then
                echo -e "${project}\t${run}\t\tno finished attempt\t\t\t\t\t\t" >> "${out}"
                continue
            fi
            for done_file in "${dirs[@]}"; do
                d="${done_file%.done}"
                sj="${d}/${run}!${study}!grcm38!sra.sjout.zst"
                if [[ ! -e "${sj}" ]]; then
                    echo -e "${project}\t${run}\t${d}\tno sjout file\t\t\t\t\t\t" >> "${out}"
                    continue
                fi
                set +e
                zstd -dc "$(readlink -f "${sj}")" 2> /dev/null |
                    awk -F'\t' -v p="${project}" -v r="${run}" -v badf="${bad}" '
                        NR == 1 { first = $1 }
                        { last = $1 }
                        !(NF == 9 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $4 ~ /^[0-9]+$/ && $5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $7 ~ /^[0-9]+$/ && $8 ~ /^[0-9]+$/ && $9 ~ /^[0-9]+$/) {
                            nbad++
                            if (nbad == 1) { fl = NR; fline = $0; gsub(/\t/, " ", fline) }
                            line = $0; gsub(/\t/, " ", line)
                            print p "\t" r "\t" NR "\t" line >> badf
                        }
                        END { printf "%d\t%d\t%s\t%s\t%s\t%s", NR, nbad, fl, fline, first, last }
                    ' > "${OUTDIR}/.stats.${SLURM_ARRAY_TASK_ID}"
                status=("${PIPESTATUS[@]}")
                set -e
                if [[ ${status[0]} -eq 0 ]]; then full=yes; else full=no; fi
                echo -e "${project}\t${run}\t${d}\t${full}\t$(cat "${OUTDIR}/.stats.${SLURM_ARRAY_TASK_ID}")" >> "${out}"
            done
        done < "${samples}"
    done
rm -f "${OUTDIR}/.stats.${SLURM_ARRAY_TASK_ID}" "${OUTDIR}/.samples.${SLURM_ARRAY_TASK_ID}"
echo "Files scanned: $(($(wc -l < "${out}") - 1))"
echo "Malformed lines: $(($(wc -l < "${bad}") - 1))"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
