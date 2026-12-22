#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=01_bigwig_inventory
#SBATCH -c 8
#SBATCH -t 0-12:00:00
#SBATCH -o logs/01_bigwig_inventory.%a.txt
#SBATCH -e logs/01_bigwig_inventory.%a.txt
#SBATCH --array=1-20%10

## gencode_latest_counts_plan.md, step 1: which recount3 samples have their
## BigWig coverage files at JHPCE? Counts for a new annotation have to come
## from them (the per-run exon sums of 2020 only cover the exons of the 2020
## annotations).
##
## For every sample, this looks for its all.bw file: recount3's sums come from
## all the reads, so unique.bw is not needed. Some backups only have it
## compressed (all.bw.zst; all the mouse ones of some tranches, for example),
## which megadepth can use after decompressing it on the node's local disk.
## Only the first 4 bytes of each file are read, to check that it starts with
## the BigWig magic number (26 fc 8f 88) or, for all.bw.zst, the zstd one
## (28 b5 2f fd). The GTEx and TCGA BigWig files are public on the recount3
## mirrors, so they can be opened too (decided on 2026-12-21).
## Runs can have several attempts: every attempt folder with a .done marker is
## tried, and the first one with a good all.bw (or else all.bw.zst) is used.
## * human (sra, gtex, tcga): the backup folder and attempt of each sample, as
##   found by code/human/03_per_run/01_scan_runs.sh (runs.*.tsv); samples
##   without one are listed as "no backup"
## * mouse (sra): the samples of the recount3 metadata
##   (mouse/data_sources/sra/metadata/sra.recount_project.MD.gz, 3.5 MB),
##   looked for in mouse_tranche_backups/sra_mouse_v1_*/<lo>/<project>/<run lo>/<run>
##   (attempts with a .done marker), and in the realigned runs of
##   code/mouse/06_realign/04_realign_runs.sh
##
## Each array task takes every 20th sample. Writes
## processed-data/gencode_latest/01_bigwig_inventory/samples.<task>.tsv, and
## task 1 also writes the sample lists. 02_bigwig_summary.sh sums them up.
##
## Usage: sbatch 01_bigwig_inventory.sh

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

MAINDIR=$(git rev-parse --show-toplevel)
OUTDIR="${MAINDIR}/processed-data/gencode_latest/01_bigwig_inventory"
SCAN="${MAINDIR}/processed-data/human/03_per_run"
MOUSE_BACKUPS=/dcs04/hansen/data/recount3/mouse_tranche_backups
MOUSE_REALIGNED="${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs"
N_TASKS=${SLURM_ARRAY_TASK_COUNT:-20}
mkdir -p "${OUTDIR}"

## Sample lists (written by task 1; the other tasks wait for them)
LIST="${OUTDIR}/all_samples.tsv"
if [[ "${SLURM_ARRAY_TASK_ID}" == "1" && ! -s "${LIST}" ]]; then
    {
        ## organism, source, project, run, folder with the files (or NA)
        for s in sra gtex tcga; do
            d="${SCAN}/01_scan_runs"
            [[ "${s}" != "sra" ]] && d="${d}_${s}"
            ## Matched by project and rail id. Runs with several finished
            ## attempts have no attempt in runs.*.tsv: their backup folder is
            ## searched for one ("glob:")
            awk -F'\t' -v OFS='\t' -v s="${s}" '
                NR == FNR { if (FNR > 1) { key = $1 "\t" $2; order[++n] = key; run[key] = $3 }; next }
                FNR > 1 && $5 != "" && $5 != "NA" { dir[$1 "\t" $3] = ($7 != "" && $7 != "NA") ? $5 "/" $7 : "glob:" $5 }
                END { for (i = 1; i <= n; i++) { split(order[i], k, "\t"); print "human", s, k[1], run[order[i]], (order[i] in dir ? dir[order[i]] : "NA") } }' \
                <(zcat "${SCAN}/00_list_samples/samples_${s}.tsv.gz") "${d}"/runs.*.tsv
        done
        curl -sSfL --retry 5 https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/metadata/sra.recount_project.MD.gz |
            zcat | awk -F'\t' -v OFS='\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } { print "mouse", "sra", $c["project"], $c["external_id"], "find" }'
    } > "${LIST}.tmp"
    mv "${LIST}.tmp" "${LIST}"
fi
while [[ ! -s "${LIST}" ]]; do sleep 30; done
echo "Samples: $(wc -l < "${LIST}")"

magic_of() {
    head -c 4 "$1" | od -An -tx1 | tr -d ' \n'
}
export -f magic_of

check_sample() {
    local organism=$1 source=$2 project=$3 run=$4 dir=$5 d f base
    local -a cands=()
    if [[ "${dir}" == "find" ]]; then
        local realigned="${MOUSE_REALIGNED}/${project: -2}/${project}/${run: -2}/${run}/realigned_att0"
        [[ -f "${realigned}.done" && -d "${realigned}" ]] && cands+=("${realigned}")
        for done_file in "${MOUSE_BACKUPS}"/sra_mouse_v1_*/"${project: -2}/${project}/${run: -2}/${run}"/*_att*.done; do
            [[ -e "${done_file}" && -d "${done_file%.done}" ]] && cands+=("${done_file%.done}")
        done
    elif [[ "${dir}" != "NA" ]]; then
        ## the attempt found by the scan, then the other attempts of the run
        base="${dir#glob:}"
        [[ "${dir}" != glob:* ]] && { [[ -d "${dir}" ]] && cands+=("${dir}"); base=$(dirname "${dir}"); }
        for done_file in "${base}"/*_att*.done; do
            [[ -e "${done_file}" && -d "${done_file%.done}" && "${done_file%.done}" != "${dir}" ]] && cands+=("${done_file%.done}")
        done
    fi
    if [[ "${#cands[@]}" == "0" ]]; then
        echo -e "${organism}\t${source}\t${project}\t${run}\tNA\tNA\tNA\tNA\t0"
        return
    fi
    ## first pass: all.bw that starts as a BigWig file; second: all.bw.zst
    ## that starts as a zstd file; otherwise report the first file found
    local best="" first=""
    for d in "${cands[@]}"; do
        f=$(compgen -G "${d}/*.all.bw" | head -n 1 || true)
        if [[ -n "${f}" ]]; then
            [[ -z "${first}" ]] && first="${d}\tbw\t$(stat -c %s "${f}")\t$(magic_of "${f}")"
            [[ "$(magic_of "${f}")" == "26fc8f88" ]] && { best="${d}\tbw\t$(stat -c %s "${f}")\tyes"; break; }
        fi
    done
    if [[ -z "${best}" ]]; then
        for d in "${cands[@]}"; do
            f=$(compgen -G "${d}/*.all.bw.zst" | head -n 1 || true)
            if [[ -n "${f}" ]]; then
                [[ -z "${first}" ]] && first="${d}\tzst\t$(stat -c %s "${f}")\t$(magic_of "${f}")"
                [[ "$(magic_of "${f}")" == "28b52ffd" ]] && { best="${d}\tzst\t$(stat -c %s "${f}")\tyes"; break; }
            fi
        done
    fi
    if [[ -n "${best}" ]]; then
        echo -e "${organism}\t${source}\t${project}\t${run}\t${best}\t${#cands[@]}"
    elif [[ -n "${first}" ]]; then
        echo -e "${organism}\t${source}\t${project}\t${run}\t${first}\t${#cands[@]}" |
            awk -F'\t' -v OFS='\t' '{ $8 = "no"; print }'
    else
        echo -e "${organism}\t${source}\t${project}\t${run}\t${cands[0]}\tNA\tNA\tNA\t${#cands[@]}"
    fi
}
export -f check_sample
export MOUSE_BACKUPS MOUSE_REALIGNED

{
    echo -e "organism\tsource\tproject\trun\tdir\tall_bw_file\tall_bw_bytes\tall_bw_magic\tattempt_dirs"
    awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' "${LIST}" |
        parallel -j "${SLURM_CPUS_PER_TASK:-8}" --colsep '\t' -k check_sample {1} {2} {3} {4} {5}
} > "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv.tmp"
mv "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv.tmp" "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv"
echo "Samples checked: $(($(wc -l < "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv") - 1))"

echo "**** Job ends ****"
date
