#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=05_check_realigned
#SBATCH -c 1
#SBATCH -t 0-04:00:00
#SBATCH -o logs/05_check_realigned.txt
#SBATCH -e logs/05_check_realigned.txt
#SBATCH --mail-type=ALL

## Check the runs realigned by 04_realign_runs.sh against their 2020 files in
## the backups (every attempt directory of the run), for each file the
## unifier uses for the counts: all and unique exon_bw_count, sjout,
## bamcount_auc.tsv and bamcount_frag.tsv.
##
## The 2020 files of these runs are not only truncated: some have blocks of
## lines missing in the middle, where the line before the gap is glued to the
## line after it (for example line 96,139 of the all.exon_bw_count file of
## SRR6340711 in SRP126053 is "chr11 68971668 68971782 0chr11 69034948
## 69035504 0", and the 158 rows in between are missing). And the lines of
## bamcount_frag.tsv come in no fixed order. So the lines are matched
## regardless of their position: each line of the 2020 file (decompressed as
## far as it can be) is looked for among the lines of the realigned file.
## Lines that are not found are "malformed" if they are glued lines: they
## have a different number of fields than the lines of the realigned file, or
## they are a line of the realigned file with the start of a cut line in
## front of it (for example "chrchr13 62456747 62456932 51" in the
## all.exon_bw_count file of ERR1512979). Other lines are "differing". Status:
##   identical: same content
##   matches: every line of the 2020 file is in the realigned file, except
##       malformed ones
##   different: some well-formed line of the 2020 file is not in the
##       realigned file
##   missing in 2020 / missing in new
## Results: processed-data/mouse/06_realign/05_check_realigned/check.tsv

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
## Runs of 03_list_runs.sh and 08_list_cut_sjout.sh
RUNS_FILES=("${MAINDIR}/processed-data/mouse/06_realign/03_list_runs/runs.tsv")
if [[ -f "${MAINDIR}/processed-data/mouse/06_realign/08_list_cut_sjout/runs.tsv" ]]; then
    RUNS_FILES+=("${MAINDIR}/processed-data/mouse/06_realign/08_list_cut_sjout/runs.tsv")
fi
INDIR="${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs"
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/05_check_realigned"
mkdir -p "${OUTDIR}"
T=$(mktemp -d "/tmp/${USER}_check_realigned_XXXXXX")
trap 'rm -rf "${T}"' EXIT

## Decompressed content, as far as it goes, and whether it decompressed fully
content() {
    case "$1" in
        *.zst) zstd -dc "$(readlink -f "$1")" 2> /dev/null ;;
        *) cat "$1" ;;
    esac
}

echo -e "project\trun\tattempt_2020\tfile\tstatus\tlines_2020\tlines_new\tlines_found\tlines_malformed\tlines_differing" > "${OUTDIR}/check.tsv"
for f in "${RUNS_FILES[@]}"; do tail -n +2 "${f}"; done | while IFS=$'\t' read -r STUDY RUN reason; do
    new_dir="${INDIR}/${STUDY: -2}/${STUDY}/${RUN: -2}/${RUN}/realigned_att0"
    prefix="${RUN}!${STUDY}!grcm38!sra"
    if [[ ! -f "${new_dir}.done" ]]; then
        echo -e "${STUDY}\t${RUN}\t\t\tnot realigned\t\t\t\t\t" >> "${OUTDIR}/check.tsv"
        continue
    fi
    for old_dir in $(ls -d "${BACKUPS}"/sra_mouse_v1_*/"${STUDY: -2}/${STUDY}/${RUN: -2}/${RUN}"/*_att* | grep -v '\.done$'); do
        att=$(basename "${old_dir}")
        for suffix in all.exon_bw_count.zst unique.exon_bw_count.zst sjout.zst bamcount_auc.tsv bamcount_frag.tsv; do
            old="${old_dir}/${prefix}.${suffix}"
            new="${new_dir}/${prefix}.${suffix}"
            if [[ ! -e "${old}" ]]; then
                echo -e "${STUDY}\t${RUN}\t${att}\t${suffix}\tmissing in 2020\t\t\t\t\t" >> "${OUTDIR}/check.tsv"
                continue
            fi
            if [[ ! -e "${new}" ]]; then
                echo -e "${STUDY}\t${RUN}\t${att}\t${suffix}\tmissing in new\t\t\t\t\t" >> "${OUTDIR}/check.tsv"
                continue
            fi
            content "${old}" > "${T}/old"
            content "${new}" > "${T}/new"
            if cmp -s "${T}/old" "${T}/new"; then
                n=$(wc -l < "${T}/new")
                echo -e "${STUDY}\t${RUN}\t${att}\t${suffix}\tidentical\t${n}\t${n}\t${n}\t0\t0" >> "${OUTDIR}/check.tsv"
                continue
            fi
            ## The last line of the 2020 file counts even without its newline
            read -r n_old n_new n_found n_malformed n_diff < <(awk -F'\t' '
                NR == FNR { seen[$0]++; all[$0] = 1; nf[NF]++; n_new++; next }
                FNR == 1 { for (k in nf) if (nf[k] > nf[want] + 0) want = k }
                { n_old++ }
                seen[$0] > 0 { seen[$0]--; found++; next }
                NF != want { malformed++; next }
                { for (i = 2; i <= length($1); i++) if (substr($0, i) in all) { malformed++; next } }
                { diff++ }
                END { print n_old + 0, n_new + 0, found + 0, malformed + 0, diff + 0 }' "${T}/new" "${T}/old")
            if [[ ${n_diff} -eq 0 ]]; then status=matches; else status=different; fi
            echo -e "${STUDY}\t${RUN}\t${att}\t${suffix}\t${status}\t${n_old}\t${n_new}\t${n_found}\t${n_malformed}\t${n_diff}" >> "${OUTDIR}/check.tsv"
        done
    done
done
echo "Statuses by file:"
tail -n +2 "${OUTDIR}/check.tsv" | cut -f 4,5 | sort | uniq -c

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.2
## available from http://research.libd.org/slurmjobs/
