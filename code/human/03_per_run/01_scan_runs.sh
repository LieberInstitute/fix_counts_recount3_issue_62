#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=01_scan_runs
#SBATCH -c 4
#SBATCH -t 0-12:00:00
#SBATCH -o logs/01_scan_runs.%a.txt
#SBATCH -e logs/01_scan_runs.%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-100%25

## Scan the per-run recount-pump files of every recount3 human SRA sample in
## the backups (human_tranche_backups/sra_human_v3_*), for the problems we
## found in mouse: exon sums files (exon_bw_count) that are truncated, miss
## blocks of rows or have glued lines, which shifted the published counts,
## and STAR junction files (sjout) with glued lines or cut off early, which
## gave 2 junctions bogus counts (see code/mouse/README.md).
##
## For each backup directory of each sample of 00_list_samples (several if
## its run is backed up in several tranches), in each finished attempt
## directory (*_att*.done; some runs have up to 4):
## * all and unique exon_bw_count files: whether zstd decompresses them
##   fully, their number of rows, and whether their first 3 columns are
##   exactly the hg38 disjoint exons of the unifier references
##   (exons.w_header.bed.gz), in the same order, which checks every row.
## * bamcount_auc.tsv: its ALL_READS_ALL_BASES value (the total coverage of
##   all reads; "empty" if the file is empty). Runs where no read aligned
##   (such as 20 runs of SRP194624, with 0 of 4 reads aligned) have exon sums
##   files with 0 rows and a coverage of 0, which the 2020 unifier turned
##   into counts of 0, as it should.
## * sjout: whether zstd decompresses it fully, its number of lines, the
##   number of malformed lines (not 9 tab separated fields with numbers in
##   all but the first) and the first of them, and its first and last
##   chromosome. Malformed lines go to malformed_lines.<task>.tsv.
## Files that end early are checked against bamcount_jx.tsv.zst in a later
## step, as code/mouse/05_junctions/03_check_sjout_ends.sh did.
##
## Results: processed-data/human/03_per_run/01_scan_runs/runs.<task>.tsv.
## Each task scans every 100th project.
##
## With SOURCE=gtex, it scans instead the GTEx samples of
## 00_list_samples_gtex.sh, in
## gtex_monorail_output/recount_pump_output/gtexv6/82/SRP012682/<last 2
## characters of the run>/<run>/<attempt> (files named
## <run>!SRP012682!hg38!sra.*) or in
## gtex_monorail_output/recount_pump_output/gtexv8/v8/gtexv8/<last 2
## characters of the sample id>/<sample id>/<attempt> (files named
## <sample id>!gtexv8!hg38!rsync.*), into
## processed-data/human/03_per_run/01_scan_runs_gtex/runs.<task>.tsv. Each
## task scans every 100th sample. Only the files listed above are read (no
## file with read sequences or variants).
##
## With SOURCE=tcga, it scans the TCGA samples of 00_list_samples_tcga.sh in
## tcga_monorail_output/recount_pump_output/ga/tcga/<last 2 characters of
## the run>/<run>/<attempt> (files named <run>!tcga!hg38!gdc.*), into
## processed-data/human/03_per_run/01_scan_runs_tcga/runs.<task>.tsv, every
## 100th sample per task.
##
## Usage: sbatch 01_scan_runs.sh (or, to test on some projects,
## sbatch --array=1 --export=ALL,PROJECTS="SRP194624 DRP001150" 01_scan_runs.sh,
## or, to scan some samples again, with SAMPLES_FILE set to a file with the
## columns of samples_sra.tsv.gz without a header, and SUFFIX to the name of
## the output files). For GTEx (and likewise for TCGA, with tcga):
## sbatch -o logs/01_scan_runs_gtex.%a.txt -e logs/01_scan_runs_gtex.%a.txt \
##     --export=ALL,SOURCE=gtex 01_scan_runs.sh

set -e

echo "**** Job starts ****"
date
echo "Task id: ${SLURM_ARRAY_TASK_ID}"
echo "Node name: ${HOSTNAME}"

MAINDIR=$(git rev-parse --show-toplevel)
RECOUNT3=$(readlink -f "${MAINDIR}/raw-data/recount3")
SOURCE="${SOURCE:-sra}"
echo "Source: ${SOURCE}"
case "${SOURCE}" in
    sra)
        SAMPLES="${MAINDIR}/processed-data/human/03_per_run/00_list_samples/samples_sra.tsv.gz"
        OUTDIR="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs"
        ;;
    gtex)
        SAMPLES="${MAINDIR}/processed-data/human/03_per_run/00_list_samples/samples_gtex.tsv.gz"
        OUTDIR="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs_gtex"
        ;;
    tcga)
        SAMPLES="${MAINDIR}/processed-data/human/03_per_run/00_list_samples/samples_tcga.tsv.gz"
        OUTDIR="${MAINDIR}/processed-data/human/03_per_run/01_scan_runs_tcga"
        ;;
    *)
        echo "Unknown SOURCE: ${SOURCE}" >&2
        exit 1
        ;;
esac
BACKUPS="${RECOUNT3}/human_tranche_backups"
GTEX6="${RECOUNT3}/gtex_monorail_output/recount_pump_output/gtexv6/82/SRP012682"
GTEX8="${RECOUNT3}/gtex_monorail_output/recount_pump_output/gtexv8/v8/gtexv8"
TCGA="${RECOUNT3}/tcga_monorail_output/recount_pump_output/ga/tcga"
EXONS="${RECOUNT3}/monorail-external/hg38_unify/exons.w_header.bed.gz"
N_TASKS=100
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "/tmp/${USER}_01_scan_runs_${SLURM_ARRAY_TASK_ID}_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

## The md5 sum of the coordinates of the hg38 disjoint exons, which the
## first 3 columns of a complete exon_bw_count file must match
NUM_EXONS=$(zcat "${EXONS}" | tail -n +2 | wc -l)
EXONS_MD5=$(zcat "${EXONS}" | tail -n +2 | cut -f 1-3 | md5sum | cut -d ' ' -f 1)
echo "hg38 disjoint exons: ${NUM_EXONS} (md5 of their coordinates: ${EXONS_MD5})"
export SOURCE BACKUPS GTEX6 GTEX8 TCGA NUM_EXONS EXONS_MD5 TMP

if [[ -n "${SAMPLES_FILE}" ]]; then
    suffix="${SUFFIX:?SUFFIX is needed with SAMPLES_FILE}"
    cp "${SAMPLES_FILE}" "${TMP}/samples.tsv"
elif [[ -n "${PROJECTS}" ]]; then
    suffix="test"
    zcat "${SAMPLES}" | awk -F'\t' -v p="${PROJECTS}" 'BEGIN { n = split(p, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
        NR > 1 && ($1 in keep)' > "${TMP}/samples.tsv"
elif [[ "${SOURCE}" == "gtex" || "${SOURCE}" == "tcga" ]]; then
    suffix="${SLURM_ARRAY_TASK_ID}"
    zcat "${SAMPLES}" | tail -n +2 | awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' > "${TMP}/samples.tsv"
else
    suffix="${SLURM_ARRAY_TASK_ID}"
    zcat "${SAMPLES}" | tail -n +2 | cut -f 1 | sort -u |
        awk -v t="${SLURM_ARRAY_TASK_ID}" -v n="${N_TASKS}" '(NR - 1) % n == t - 1' > "${TMP}/projects.txt"
    zcat "${SAMPLES}" | awk -F'\t' 'NR == FNR { keep[$1] = 1; next } FNR > 1 && ($1 in keep)' "${TMP}/projects.txt" - > "${TMP}/samples.tsv"
fi
echo "Samples: $(wc -l < "${TMP}/samples.tsv")"

## Status, number of rows and whether the coordinates match, of an exon sums
## file
check_exon() {
    local f=$1 status md5 rows
    if [[ ! -e "${f}" ]]; then
        echo -e "missing\tNA\tNA"
        return
    fi
    status=ok
    if ! zstd -t -q "${f}" 2> /dev/null; then status=zstd_error; fi
    md5=$(zstd -dc "${f}" 2> /dev/null | cut -f 1-3 | md5sum | cut -d ' ' -f 1)
    if [[ "${md5}" == "${EXONS_MD5}" ]]; then
        echo -e "${status}\t${NUM_EXONS}\tyes"
    else
        rows=$(zstd -dc "${f}" 2> /dev/null | wc -l)
        echo -e "${status}\t${rows}\tno"
    fi
}

## Status and stats of a STAR junction file; malformed lines to <bad>
check_sjout() {
    local f=$1 bad=$2 project=$3 run=$4 status
    if [[ ! -e "${f}" ]]; then
        echo -e "missing\tNA\tNA\tNA\tNA\tNA\tNA"
        return
    fi
    status=ok
    if ! zstd -t -q "${f}" 2> /dev/null; then status=zstd_error; fi
    echo -e "${status}\t$(zstd -dc "${f}" 2> /dev/null | awk -F'\t' -v p="${project}" -v r="${run}" -v badf="${bad}" '
        NR == 1 { first = $1 }
        { last = $1 }
        !(NF == 9 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $4 ~ /^[0-9]+$/ && $5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $7 ~ /^[0-9]+$/ && $8 ~ /^[0-9]+$/ && $9 ~ /^[0-9]+$/) {
            nbad++
            line = $0; gsub(/\t/, " ", line)
            if (nbad == 1) { fl = NR; fline = line }
            print p "\t" r "\t" NR "\t" line >> badf
        }
        END { printf "%d\t%d\t%s\t%s\t%s\t%s", NR, nbad, (nbad ? fl : "NA"), (nbad ? fline : "NA"), (NR ? first : "NA"), (NR ? last : "NA") }')"
}

## One row per finished attempt of each backup directory of a sample (or one
## row if it has none)
check_sample() {
    local project rail_id run sample_id dirs d attempts a prefix auc n_dirs
    IFS=$'\t' read -r project rail_id run sample_id <<< "$1"
    shopt -s nullglob
    if [[ "${SOURCE}" == "gtex" ]]; then
        dirs=()
        [[ -d "${GTEX6}/${run: -2}/${run}" ]] && dirs+=("${GTEX6}/${run: -2}/${run}")
        [[ -n "${sample_id}" && -d "${GTEX8}/${sample_id: -2}/${sample_id}" ]] && dirs+=("${GTEX8}/${sample_id: -2}/${sample_id}")
    elif [[ "${SOURCE}" == "tcga" ]]; then
        dirs=()
        [[ -d "${TCGA}/${run: -2}/${run}" ]] && dirs+=("${TCGA}/${run: -2}/${run}")
    else
        dirs=("${BACKUPS}"/sra_human_v3_*/"${project: -2}/${project}/${run: -2}/${run}")
    fi
    n_dirs=${#dirs[@]}
    if [[ ${n_dirs} -eq 0 ]]; then
        echo -e "${project}\t${run}\t${rail_id}\t0\tNA\t0\tNA$(printf '\tNA%.0s' {1..14})"
        return
    fi
    for d in "${dirs[@]}"; do
        attempts=("${d}"/*_att*.done)
        if [[ ${#attempts[@]} -eq 0 ]]; then
            echo -e "${project}\t${run}\t${rail_id}\t${n_dirs}\t${d}\t0\tNA$(printf '\tNA%.0s' {1..14})"
            continue
        fi
        for a in "${attempts[@]}"; do
            a=${a%.done}
            if [[ "${d}" == "${GTEX8}"/* ]]; then
                prefix="${a}/${sample_id}!gtexv8!hg38!rsync"
            elif [[ "${d}" == "${TCGA}"/* ]]; then
                prefix="${a}/${run}!tcga!hg38!gdc"
            elif [[ "${d}" == "${GTEX6}"/* ]]; then
                prefix="${a}/${run}!SRP012682!hg38!sra"
            else
                prefix="${a}/${run}!${project}!hg38!sra"
            fi
            auc=NA
            if [[ -e "${prefix}.bamcount_auc.tsv" ]]; then
                auc=$(awk -F'\t' '$1 == "ALL_READS_ALL_BASES" { print $2; f = 1 } END { if (!f) print "empty" }' "${prefix}.bamcount_auc.tsv")
            fi
            echo -e "${project}\t${run}\t${rail_id}\t${n_dirs}\t${d}\t${#attempts[@]}\t$(basename "${a}")\t$(check_exon "${prefix}.all.exon_bw_count.zst")\t$(check_exon "${prefix}.unique.exon_bw_count.zst")\t${auc}\t$(check_sjout "${prefix}.sjout.zst" "${TMP}/bad.${run}" "${project}" "${run}")"
        done
    done
}
export -f check_exon check_sjout check_sample

runs="${OUTDIR}/runs.${suffix}.tsv"
bad="${OUTDIR}/malformed_lines.${suffix}.tsv"
{
    echo -e "project\trun\trail_id\tn_backup_dirs\tbackup_dir\tn_finished_attempts\tattempt\texon_all_status\texon_all_rows\texon_all_coordinates_match\texon_unique_status\texon_unique_rows\texon_unique_coordinates_match\tauc_all_reads_all_bases\tsjout_status\tsjout_lines\tsjout_malformed\tsjout_first_malformed_line_number\tsjout_first_malformed_line\tsjout_first_chromosome\tsjout_last_chromosome"
    xargs -d '\n' -P "${SLURM_CPUS_PER_TASK:-1}" -I {} bash -c 'check_sample "$1"' _ {} < "${TMP}/samples.tsv" | sort -k1,1 -k2,2
} > "${runs}"
{
    echo -e "project\trun\tline_number\tline"
    cat "${TMP}"/bad.* 2> /dev/null || true
} > "${bad}"

echo "Rows: $(($(wc -l < "${runs}") - 1))"
echo "Backup directories per sample:"
tail -n +2 "${runs}" | awk -F'\t' '!s[$2]++ { print $4 }' | sort | uniq -c
echo "Exon files (all, unique) by status and coordinates match, and whether the run has coverage:"
tail -n +2 "${runs}" | awk -F'\t' -v OFS='\t' '{ print $8, $10, $11, $13, ($14 == "NA" || $14 == "empty" ? $14 : ($14 > 0 ? "coverage" : "no coverage")) }' | sort | uniq -c
echo "Missing or empty bamcount_auc.tsv: $(tail -n +2 "${runs}" | awk -F'\t' '$6 > 0 && ($14 == "NA" || $14 == "empty")' | wc -l)"
echo "STAR junction files by status: $(tail -n +2 "${runs}" | cut -f 15 | sort | uniq -c | tr '\n' ' ')"
echo "STAR junction files with malformed lines: $(tail -n +2 "${runs}" | awk -F'\t' '$17 != "NA" && $17 > 0' | wc -l)"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
