#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=01_missing_samples_sjout
#SBATCH -c 4
#SBATCH -t 0-06:00:00
#SBATCH -o logs/01_missing_samples_sjout.txt
#SBATCH -e logs/01_missing_samples_sjout.txt
#SBATCH --mail-type=ALL

## Do the human samples missing from the published junction files have
## junctions? 01_published/01_check_headers.sh found 698 samples of 71 SRA
## projects missing from their junction ALL.ID file, and 14 SRA projects
## without junction files. Samples without any junctions are left out of the
## junction files on purpose (https://github.com/LieberInstitute/recount3/issues/34),
## but in mouse, samples with junctions were also missing (see
## code/mouse/04_explore/02_junction_samples.sh).
##
## For each of these samples (all the samples of the projects without
## junction files), finds the finished attempt directory of its run in the
## human backups (sra_human_v3_*) and reports, from its STAR junction file
## (sjout.zst): whether zstd decompresses it fully, its number of lines, the
## number of junctions with at least 1 read (unique + multi), the number of
## malformed lines (not 9 tab separated fields with numbers in all but the
## first), and its last chromosome, plus the number of uniquely mapped reads
## in its STAR log and the number of junctions that bamcount found in its BAM
## file (bamcount_jx.tsv.zst), which, unlike STAR's junction file, are not
## filtered by the number of reads that support them.
##
## Results, in processed-data/human/02_junctions/01_missing_samples_sjout/:
## * samples.tsv: one row per sample.
## * projects.tsv: one row per project, with the number of samples missing,
##   with junctions, without junctions and whose STAR file could not be
##   checked.
##
## Usage: sbatch 01_missing_samples_sjout.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
CHECK="${MAINDIR}/processed-data/human/01_published"
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/human_tranche_backups
OUTDIR="${MAINDIR}/processed-data/human/02_junctions/01_missing_samples_sjout"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "/tmp/${USER}_01_missing_samples_sjout_XXXXXX")
trap 'rm -rf "${TMP}"' EXIT
export BACKUPS TMP

## Samples missing from the ALL.ID files: project, rail_id, run, reason
awk -F'\t' 'FNR > 1 && $2 == "junctions.ALL.ID" && $3 == "missing" { print $1 "\t" $4 "\t" $5 "\tmissing from ALL.ID" }' \
    "${CHECK}"/01_check_headers/samples.*.tsv > "${TMP}/samples.tsv"
echo "Samples missing from ALL.ID files: $(wc -l < "${TMP}/samples.tsv")"

## All the samples of the projects without junction files, from their
## metadata
awk -F'\t' 'NR > 1 && $3 == "junctions.ALL.ID" && $4 == "http_404" { print $1 }' \
    "${CHECK}/02_summarize_headers/problems.tsv" |
    while read -r project; do
        url=$(awk -F'\t' -v p="${project}" '$1 == p { print $6 "/metadata/" $5 "/" p "/" $2 ".recount_project." p ".MD.gz" }' \
            "${CHECK}/00_list_projects/projects.tsv")
        curl -sSf --retry 5 "${url}" | gzip -dc | awk -F'\t' -v p="${project}" '
            NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
            { print p "\t" $c["rail_id"] "\t" $c["external_id"] "\tproject without junction files" }'
    done >> "${TMP}/samples.tsv"
echo "Samples to check: $(wc -l < "${TMP}/samples.tsv")"

## Status and stats of the STAR files of one backup directory of a run
check_dir() {
    local dir=$1 attempts sj status=ok stats="NA NA NA NA" uniq=NA n_bamcount=NA
    shopt -s nullglob
    attempts=("${dir}"/*_att*.done)
    if [[ ${#attempts[@]} -ne 1 ]]; then
        status="${#attempts[@]} finished attempts"
    else
        sj=("${attempts[0]%.done}"/*sjout.zst)
        if [[ ${#sj[@]} -ne 1 ]]; then
            status="no sjout file"
        else
            if ! zstd -t -q "${sj[0]}" 2> /dev/null; then status="sjout not fully decompressed"; fi
            stats=$(zstd -dc "${sj[0]}" 2> /dev/null | awk -F'\t' '
                { last = $1 }
                $7 + $8 > 0 { jx++ }
                !(NF == 9 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $4 ~ /^[0-9]+$/ && $5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $7 ~ /^[0-9]+$/ && $8 ~ /^[0-9]+$/ && $9 ~ /^[0-9]+$/) { bad++ }
                END { print NR + 0, jx + 0, bad + 0, (NR ? last : "none") }')
            uniq=$(awk -F'|' '/Uniquely mapped reads number/ { gsub(/[ \t]/, "", $2); print $2; exit }' \
                "${attempts[0]%.done}"/*align.log 2> /dev/null)
            sj=("${attempts[0]%.done}"/*bamcount_jx.tsv.zst)
            if [[ ${#sj[@]} -eq 1 ]]; then n_bamcount=$(zstd -dc "${sj[0]}" 2> /dev/null | wc -l); fi
        fi
    fi
    echo "${status}|${stats} ${uniq:-NA} ${n_bamcount}"
}

## A run backed up in several directories (tranches) is checked in all of
## them, and its stats are kept only if they are the same in all of them
check_sample() {
    local project rail_id run reason dirs d res first status stats
    IFS=$'\t' read -r project rail_id run reason <<< "$1"
    shopt -s nullglob
    dirs=("${BACKUPS}"/sra_human_v3_*/"${project: -2}/${project}/${run: -2}/${run}")
    if [[ ${#dirs[@]} -eq 0 ]]; then
        status="no backup directory"
        stats="NA NA NA NA NA NA"
    else
        first=$(check_dir "${dirs[0]}")
        status=${first%%|*}
        stats=${first#*|}
        for d in "${dirs[@]:1}"; do
            res=$(check_dir "${d}")
            if [[ "${res}" != "${first}" ]]; then
                status="${#dirs[@]} backup directories that differ"
                stats="NA NA NA NA NA NA"
            fi
        done
    fi
    echo -e "${project}\t${run}\t${rail_id}\t${reason}\t${status}\t$(IFS=,; echo "${dirs[*]:-NA}")\t${stats// /$'\t'}"
}
export -f check_dir
export -f check_sample

{
    echo -e "project\trun\trail_id\treason\tstatus\tbackup_directory\tn_lines\tn_junctions_with_reads\tn_malformed\tlast_chromosome\tuniquely_mapped_reads\tn_bamcount_junctions"
    xargs -d '\n' -P "${SLURM_CPUS_PER_TASK:-1}" -I {} bash -c 'check_sample "$1"' _ {} < "${TMP}/samples.tsv" | sort -k1,1 -k2,2
} > "${OUTDIR}/samples.tsv"

awk -F'\t' 'NR > 1 {
        p = $1; r[p] = $4; n[p]++
        if ($5 != "ok") u[p]++; else if ($8 > 0) w[p]++; else wo[p]++
    }
    END {
        print "project\treason\tn_samples_checked\tn_with_junctions\tn_without_junctions\tn_not_checked"
        for (p in n) print p "\t" r[p] "\t" n[p] "\t" w[p] + 0 "\t" wo[p] + 0 "\t" u[p] + 0
    }' "${OUTDIR}/samples.tsv" | sort -t$'\t' -k4,4nr > "${OUTDIR}/projects.tsv"

echo "Samples by reason and status:"
tail -n +2 "${OUTDIR}/samples.tsv" | awk -F'\t' '{ print $4 " | " $5 " | " ($5 != "ok" ? "not checked" : ($8 > 0 ? "with junctions" : "without junctions")) }' | sort | uniq -c
echo "Samples with malformed lines: $(awk -F'\t' 'NR > 1 && $9 != "NA" && $9 > 0' "${OUTDIR}/samples.tsv" | wc -l)"
echo "Samples with junctions in bamcount_jx.tsv.zst: $(awk -F'\t' 'NR > 1 && $12 != "NA" && $12 > 0' "${OUTDIR}/samples.tsv" | wc -l), with at most $(awk -F'\t' 'NR > 1 && $12 != "NA" && $12 > m { m = $12 } END { print m + 0 }' "${OUTDIR}/samples.tsv") junctions"
echo "Samples backed up in several directories: $(awk -F'\t' 'NR > 1 && $6 ~ /,/' "${OUTDIR}/samples.tsv" | wc -l)"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
