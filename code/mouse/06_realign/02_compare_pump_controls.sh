#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=02_compare_pump_controls
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/02_compare_pump_controls.txt
#SBATCH -e logs/02_compare_pump_controls.txt
#SBATCH --mail-type=ALL

## Compare the outputs of 01_test_pump_controls.sh with the 2020 outputs of
## the same runs in the backups, file by file. Compressed files (.zst) are
## compared after decompressing them. The backups hold the BigWig files
## decompressed (all.bw), while the pump writes them compressed (all.bw.zst). Logs and timing files are skipped. The
## files the unifier uses for the counts are marked "used for counts":
## exon_bw_count (all and unique), sjout, bamcount_auc.tsv and
## bamcount_frag.tsv. For them, the number of differing lines is also given.
## Results: processed-data/mouse/06_realign/02_compare_pump_controls/comparison.tsv

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
INDIR="${MAINDIR}/processed-data/mouse/06_realign/01_test_pump_controls"
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/02_compare_pump_controls"
mkdir -p "${OUTDIR}"

content_md5() {
    case "$1" in
        *.zst) zstd -dc "$(readlink -f "$1")" 2> /dev/null | md5sum | cut -d ' ' -f 1 ;;
        *) md5sum < "$1" | cut -d ' ' -f 1 ;;
    esac
}
content() {
    case "$1" in
        *.zst) zstd -dc "$(readlink -f "$1")" 2> /dev/null ;;
        *) cat "$1" ;;
    esac
}

echo -e "run\tfile\tused_for_counts\tstatus\tlines_2020\tlines_new\tlines_differing" > "${OUTDIR}/comparison.tsv"
for RUN in SRR6691420 SRR6340820; do
    case ${RUN} in
        SRR6691420) STUDY=SRP132493 ;;
        SRR6340820) STUDY=SRP126053 ;;
    esac
    old_dir=$(ls -d "${BACKUPS}"/sra_mouse_v1_*/"${STUDY: -2}/${STUDY}/${RUN: -2}/${RUN}"/*_att* | grep -v '\.done$')
    new_dir="${INDIR}/${RUN}/output"
    echo "${RUN}: 2020 outputs in ${old_dir}"
    prefix="${RUN}!${STUDY}!grcm38!sra"
    for old in "${old_dir}/${prefix}".*; do
        f=$(basename "${old}")
        suffix=${f#"${prefix}."}
        case "${suffix}" in
            *.log | stats.json | *.zst.decompress | *.zst.err | manifest) continue ;;
        esac
        used=no
        case "${suffix}" in
            all.exon_bw_count.zst | unique.exon_bw_count.zst | sjout.zst | bamcount_auc.tsv | bamcount_frag.tsv) used=yes ;;
        esac
        new="${new_dir}/${f}"
        [[ ! -e "${new}" && -e "${new}.zst" ]] && new="${new}.zst"
        if [[ ! -e "${new}" ]]; then
            echo -e "${RUN}\t${suffix}\t${used}\tmissing in new\t\t\t" >> "${OUTDIR}/comparison.tsv"
            continue
        fi
        if [[ "$(content_md5 "${old}")" == "$(content_md5 "${new}")" ]]; then
            status=identical
        else
            status=different
        fi
        n_old="" n_new="" n_diff=""
        if [[ ${used} == yes || ${status} == different ]] && [[ ${suffix} != *.bw && ${suffix} != *.bam && ${suffix} != *.bai ]]; then
            n_old=$(content "${old}" | wc -l)
            n_new=$(content "${new}" | wc -l)
            n_diff=$(diff <(content "${old}") <(content "${new}") | grep -c '^[<>]' || true)
        fi
        echo -e "${RUN}\t${suffix}\t${used}\t${status}\t${n_old}\t${n_new}\t${n_diff}" >> "${OUTDIR}/comparison.tsv"
    done
    ## Files made now but not in 2020
    for new in "${new_dir}/${prefix}".*; do
        f=$(basename "${new}")
        [[ -e "${old_dir}/${f}" || -e "${old_dir}/${f%.zst}" ]] || echo -e "${RUN}\t${f#"${prefix}."}\tno\tnew only\t\t\t" >> "${OUTDIR}/comparison.tsv"
    done
done
column -t -s $'\t' "${OUTDIR}/comparison.tsv"

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
