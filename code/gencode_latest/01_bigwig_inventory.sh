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
## For every sample, this looks for its all.bw and unique.bw files and their
## sizes. For SRA (human and mouse), it also checks that they start with the
## BigWig magic number (bytes 26 fc 8f 88): only the first 4 bytes are read.
## The GTEx and TCGA files (dbGaP) are not opened, only listed: their
## magic column is "not_read".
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

check_sample() {
    local organism=$1 source=$2 project=$3 run=$4 dir=$5 bw f size magic out=""
    if [[ "${dir}" == glob:* ]]; then
        local base="${dir#glob:}"
        dir=NA
        for done_file in "${base}"/*_att*.done; do
            [[ -e "${done_file}" && -d "${done_file%.done}" ]] && { dir="${done_file%.done}"; break; }
        done
    elif [[ "${dir}" == "find" ]]; then
        dir=NA
        local realigned="${MOUSE_REALIGNED}/${project: -2}/${project}/${run: -2}/${run}/realigned_att0"
        if [[ -f "${realigned}.done" ]]; then
            dir="${realigned}"
        else
            for done_file in "${MOUSE_BACKUPS}"/sra_mouse_v1_*/"${project: -2}/${project}/${run: -2}/${run}"/*_att*.done; do
                [[ -e "${done_file}" && -d "${done_file%.done}" ]] && { dir="${done_file%.done}"; break; }
            done
        fi
    fi
    for bw in all unique; do
        size=NA; magic=NA
        if [[ "${dir}" != "NA" ]]; then
            f=$(compgen -G "${dir}/*.${bw}.bw" | head -n 1 || true)
            if [[ -n "${f}" ]]; then
                size=$(stat -c %s "${f}")
                if [[ "${source}" == "sra" ]]; then
                    magic=no
                    [[ "$(head -c 4 "${f}" | od -An -tx1 | tr -d ' \n')" == "26fc8f88" ]] && magic=yes
                else
                    magic=not_read
                fi
            fi
        fi
        out="${out}\t${size}\t${magic}"
    done
    echo -e "${organism}\t${source}\t${project}\t${run}\t${dir}${out}"
}
export -f check_sample
export MOUSE_BACKUPS MOUSE_REALIGNED

{
    echo -e "organism\tsource\tproject\trun\tdir\tall_bw_bytes\tall_bw_magic\tunique_bw_bytes\tunique_bw_magic"
    awk -F'\t' -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' "${LIST}" |
        parallel -j "${SLURM_CPUS_PER_TASK:-8}" --colsep '\t' -k check_sample {1} {2} {3} {4} {5}
} > "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv.tmp"
mv "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv.tmp" "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv"
echo "Samples checked: $(($(wc -l < "${OUTDIR}/samples.${SLURM_ARRAY_TASK_ID}.tsv") - 1))"

echo "**** Job ends ****"
date
