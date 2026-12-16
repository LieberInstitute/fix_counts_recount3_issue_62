#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_junction_samples
#SBATCH -c 1
#SBATCH -t 0-12:00:00
#SBATCH -o logs/02_junction_samples.%a.txt
#SBATCH -e logs/02_junction_samples.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-20%5

## Which samples are missing from the published exon-exon junction files of the
## affected projects, even though they have junctions?
##
## In SRP170963, the published junction counts are identical to the per-run
## STAR junction files (sjout.zst) for 368 of its 369 samples, but SRR8249435
## (whose exon sums files are truncated) is missing from the junction ID file,
## although its STAR file has 13,199 junctions. Samples without any junctions
## are left out of the junction files on purpose (see
## https://github.com/LieberInstitute/recount3/issues/34), so here we check, for
## each sample in the recount3 metadata that is missing from the junction ID
## file, whether its STAR junction file in the backups has junctions.
##
## Each array task checks every 20th project of projects_all.txt and writes
## per_project/<lo>/<project>.summary.tsv and .missing.tsv. Then
## 02_junction_samples_combine.sh collects them. Submit both with:
##   jid=$(sbatch --parsable 02_junction_samples.sh)
##   sbatch --dependency=afterany:${jid} 02_junction_samples_combine.sh

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
PROJECTS_FILE="${MAINDIR}/processed-data/mouse/02_unify/00_make_project_lists/${PROJECTS_FILE:-projects_all.txt}"
OUTDIR="${MAINDIR}/processed-data/mouse/04_explore/02_junction_samples/per_project"
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
RECOUNT3_URL="http://duffel.rail.bio/recount3/mouse/data_sources/sra"
N_TASKS=${SLURM_ARRAY_TASK_COUNT:-20}

TMP=$(mktemp -d "/tmp/${USER}_02_junction_samples_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

shopt -s nullglob
awk -v n="${N_TASKS}" -v t="${SLURM_ARRAY_TASK_ID}" '(NR - 1) % n == t - 1' "${PROJECTS_FILE}" |
    while read -r PROJECT; do
        LO=${PROJECT: -2}
        mkdir -p "${OUTDIR}/${LO}"
        SUMMARY="${OUTDIR}/${LO}/${PROJECT}.summary.tsv"
        MISSING="${OUTDIR}/${LO}/${PROJECT}.missing.tsv"
        if [[ -s "${SUMMARY}" ]]; then
            continue
        fi

        ## rail_id and run of each sample in the recount3 metadata
        if ! curl -sSfL "${RECOUNT3_URL}/metadata/${LO}/${PROJECT}/sra.recount_project.${PROJECT}.MD.gz" |
            zcat | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
                { print $col["rail_id"] "\t" $col["external_id"] }' > "${TMP}/md.tsv"; then
            echo "${PROJECT}: could not read the metadata"
            continue
        fi
        ## rail_ids in the published junction ID file
        if ! curl -sSfL "${RECOUNT3_URL}/junctions/${LO}/${PROJECT}/sra.junctions.${PROJECT}.ALL.ID.gz" |
            zcat | tail -n +2 > "${TMP}/id.txt"; then
            echo "${PROJECT}: could not read the junction ID file"
            echo -e "project\tn_samples\tn_in_jxn_id\tn_jxn_id_not_in_metadata\tn_missing\tn_missing_with_junctions\tn_missing_without_junctions\tn_missing_unknown\tnote" > "${SUMMARY}"
            echo -e "${PROJECT}\t$(wc -l < "${TMP}/md.tsv")\tNA\tNA\tNA\tNA\tNA\tNA\tno junction ID file" >> "${SUMMARY}"
            continue
        fi

        echo -e "project\trun\trail_id\tstatus\tn_junctions" > "${MISSING}"
        awk -F'\t' 'NR == FNR { id[$1] = 1; next } !($1 in id)' "${TMP}/id.txt" "${TMP}/md.tsv" |
            while IFS=$'\t' read -r rail_id run; do
                rlo=${run: -2}
                rundirs=("${BACKUPS}"/sra_mouse_v1_*/"${LO}/${PROJECT}/${rlo}/${run}")
                status="sjout"
                n_jx="NA"
                if [[ ${#rundirs[@]} -ne 1 ]]; then
                    status="${#rundirs[@]} backup directories"
                else
                    attempts=("${rundirs[0]}"/*_att*.done)
                    if [[ ${#attempts[@]} -ne 1 ]]; then
                        status="${#attempts[@]} finished attempts"
                    else
                        sjs=("${rundirs[0]}/$(basename "${attempts[0]}" .done)"/*sjout.zst)
                        if [[ ${#sjs[@]} -ne 1 ]]; then
                            status="no sjout file"
                        elif ! zstd -t -q "${sjs[0]}" 2> /dev/null; then
                            status="corrupt sjout file"
                        else
                            ## Junctions with at least 1 read (unique + multi)
                            n_jx=$(zstd -dc "${sjs[0]}" | awk -F'\t' '$7 + $8 > 0' | wc -l)
                        fi
                    fi
                fi
                echo -e "${PROJECT}\t${run}\t${rail_id}\t${status}\t${n_jx}"
            done >> "${MISSING}"

        awk -F'\t' -v p="${PROJECT}" \
            -v n_md="$(wc -l < "${TMP}/md.tsv")" \
            -v n_id_extra="$(awk -F'\t' 'NR == FNR { md[$1] = 1; next } !($1 in md)' "${TMP}/md.tsv" "${TMP}/id.txt" | wc -l)" '
            NR > 1 { n++; if ($4 != "sjout") u++; else if ($5 > 0) w++; else wo++ }
            END {
                print "project\tn_samples\tn_in_jxn_id\tn_jxn_id_not_in_metadata\tn_missing\tn_missing_with_junctions\tn_missing_without_junctions\tn_missing_unknown\tnote"
                print p "\t" n_md "\t" n_md - n "\t" n_id_extra "\t" n + 0 "\t" w + 0 "\t" wo + 0 "\t" u + 0 "\t"
            }' "${MISSING}" > "${SUMMARY}"
    done

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
