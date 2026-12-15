#!/bin/bash
## Re-unify and re-sync the projects of the runs realigned by
## 04_realign_runs.sh, using the realigned files (01_unify.sh with
## REALIGNED=1), for the gene and exon sums and for the junctions. Run it
## from this directory on a JHPCE login node: bash 06_reunify.sh
##
## Only projects whose runs listed in 03_list_runs.sh were all realigned are
## redone (PROJECTS, a space separated list of projects, limits them further,
## for testing). For each, the outputs of the earlier run are moved to
## processed-data/06_realign/06_reunify/before_realign/ (01_unify.sh skips
## projects that are done, and the release manifest would count old files
## twice), then 01_unify.sh and the sync steps are submitted for them. The
## release manifest (03_sync/02_release_manifest.sh) has to be redone
## afterwards.
set -e
MAINDIR=$(git rev-parse --show-toplevel)
CODEDIR="${MAINDIR}/code"
OUTDIR="${MAINDIR}/processed-data/06_realign/06_reunify"
OLD="${OUTDIR}/before_realign"
RUNS_FILE="${MAINDIR}/processed-data/06_realign/03_list_runs/runs.tsv"
REALIGNED_DIR="${MAINDIR}/processed-data/06_realign/04_realign_runs"
mkdir -p "${OUTDIR}"

## Projects with all their listed runs realigned
LIST="${OUTDIR}/projects_$(date +%Y%m%d_%H%M%S).txt"
tail -n +2 "${RUNS_FILE}" | while IFS=$'\t' read -r study run reason; do
    if [[ -f "${REALIGNED_DIR}/${study: -2}/${study}/${run: -2}/${run}/realigned_att0.done" ]]; then
        echo -e "${study}\tyes"
    else
        echo -e "${study}\tno"
    fi
done | awk -F'\t' '{ n[$1]++; if ($2 == "yes") y[$1]++ } END { for (p in n) if (y[p] == n[p]) print p }' | sort > "${LIST}.all"
if [[ -n "${PROJECTS}" ]]; then
    grep -x -F -f <(tr ' ' '\n' <<< "${PROJECTS}") "${LIST}.all" > "${LIST}" || true
else
    cp "${LIST}.all" "${LIST}"
fi
rm "${LIST}.all"
N=$(wc -l < "${LIST}")
echo "Projects to redo: ${N} (list in ${LIST})"
cat "${LIST}"
if [[ ${N} -eq 0 ]]; then exit 1; fi

## Move the earlier outputs aside
SYNCDIR="${MAINDIR}/processed-data/03_sync/01_sync_to_recount3"
while read -r p; do
    lo=${p: -2}
    for d in "02_unify/01_unify" "05_junctions/01_unify_junctions" "03_sync/01_sync_to_recount3/comparisons"; do
        if [[ -d "${MAINDIR}/processed-data/${d}/${lo}/${p}" ]]; then
            mkdir -p "${OLD}/${d}/${lo}"
            if [[ -e "${OLD}/${d}/${lo}/${p}" ]]; then
                echo "Already moved aside before: ${OLD}/${d}/${lo}/${p}"
                exit 1
            fi
            mv "${MAINDIR}/processed-data/${d}/${lo}/${p}" "${OLD}/${d}/${lo}/"
        fi
    done
    ## Release files (the syncs write them again), keeping their paths
    (
        cd "${SYNCDIR}"
        find release complete -path "*/${lo}/${p}/*" -type f | while read -r f; do
            mkdir -p "${OLD}/03_sync/01_sync_to_recount3/$(dirname "${f}")"
            mv "${f}" "${OLD}/03_sync/01_sync_to_recount3/${f}"
        done
    )
done < "${LIST}"

## Gene and exon sums, then junctions, one project at a time each, with each
## sync starting once its project is unified
cd "${CODEDIR}/02_unify"
id1=$(sbatch --parsable --array=1-${N}%1 --export=ALL,PROJECTS_FILE="${LIST}",REALIGNED=1 01_unify.sh)
cd "${CODEDIR}/03_sync"
id2=$(sbatch --parsable --array=1-${N}%1 --export=ALL,PROJECTS_FILE="${LIST}" --dependency=aftercorr:${id1} 01_sync_to_recount3.sh)
cd "${CODEDIR}/02_unify"
id3=$(sbatch --parsable --array=1-${N}%1 --export=ALL,PROJECTS_FILE="${LIST}",REALIGNED=1,WITH_JUNCTIONS=1 01_unify.sh)
cd "${CODEDIR}/05_junctions"
id4=$(sbatch --parsable --array=1-${N}%2 --export=ALL,PROJECTS_FILE="${LIST}" --dependency=aftercorr:${id3} 01_sync_junctions.sh)
echo "Jobs: unify ${id1}, sync ${id2}, unify junctions ${id3}, sync junctions ${id4}"
