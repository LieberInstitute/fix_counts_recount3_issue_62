#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=24G
#SBATCH --job-name=11_check_rebuilt_bigwigs
#SBATCH -c 8
#SBATCH -t 0-04:00:00
#SBATCH -o logs/11_check_rebuilt_bigwigs.txt
#SBATCH -e logs/11_check_rebuilt_bigwigs.txt

## Check the runs of 10_list_broken_bigwigs.sh after 04_realign_runs.sh:
## * their all.exon_bw_count, unique.exon_bw_count, sjout and bamcount_auc.tsv
##   files must have the same content as the ones of 2020 (any attempt), as
##   only the BigWig files of 2020 are broken
## * all.bw must be a BigWig file whose total coverage (megadepth's AUC) is the
##   ALL_READS_ALL_BASES of the 2020 bamcount_auc.tsv
## Output: processed-data/mouse/06_realign/11_check_rebuilt_bigwigs/check.tsv
##
## Usage: sbatch 11_check_rebuilt_bigwigs.sh

set -e -o pipefail

echo "**** Job starts ****"
date

module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
export BACKUPS=$(readlink -f "${MAINDIR}/raw-data/recount3")/mouse_tranche_backups
export INDIR="${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs"
export SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
RUNS="${MAINDIR}/processed-data/mouse/06_realign/10_list_broken_bigwigs/runs.tsv"
OUTDIR="${MAINDIR}/processed-data/mouse/06_realign/11_check_rebuilt_bigwigs"
mkdir -p "${OUTDIR}"

content() { case "$1" in *.zst) zstd -dcq "$1" ;; *) cat "$1" ;; esac; }
export -f content

check_run() {
    local project=$1 run=$2 new old suffix same magic auc_bw auc_2020 res=""
    new="${INDIR}/${project: -2}/${project}/${run: -2}/${run}/realigned_att0"
    local prefix="${run}!${project}!grcm38!sra"
    if [[ ! -f "${new}.done" ]]; then
        echo -e "${project}\t${run}\tnot realigned\tNA\tNA\tNA\tNA\tNA\tNA\tNA"
        return
    fi
    for suffix in all.exon_bw_count.zst unique.exon_bw_count.zst sjout.zst bamcount_auc.tsv; do
        same="no"
        while read -r old; do
            cmp -s <(content "${old}") <(content "${new}/${prefix}.${suffix}") && same="yes"
        done < <(find "${BACKUPS}"/sra_mouse_v1_*/"${project: -2}/${project}/${run: -2}/${run}" -name "${prefix}.${suffix}" 2> /dev/null)
        res="${res}\t${same}"
    done
    magic=$(head -c 4 "${new}/${prefix}.all.bw" | od -An -tx1 | tr -d ' \n')
    [[ "${magic}" == "26fc8f88" ]] && magic="yes" || magic="no"
    auc_bw=$(singularity exec -B "${new}" "${SIF}" /recount-unify/rejoin/megadepth120 "${new}/${prefix}.all.bw" --auc 2> /dev/null < /dev/null |
        awk '$1 == "AUC_ALL_BASES" { print $2 }')
    auc_2020=$(find "${BACKUPS}"/sra_mouse_v1_*/"${project: -2}/${project}/${run: -2}/${run}" -name "${prefix}.bamcount_auc.tsv" 2> /dev/null |
        head -n 1 | xargs -r -d '\n' awk '$1 == "ALL_READS_ALL_BASES" { print $2 }')
    echo -e "${project}\t${run}\trealigned${res}\t${magic}\t${auc_bw}\t${auc_2020}"
}
export -f check_run

{
    echo -e "project\trun\tstatus\tsame_all_exons\tsame_unique_exons\tsame_sjout\tsame_auc\tis_bigwig\tauc_all_bw\tauc_2020"
    awk -F'\t' 'NR > 1 { print $1; print $2 }' "${RUNS}" | xargs -n 2 -P 8 bash -c 'check_run "$@"' _ | sort
} > "${OUTDIR}/check.tsv"
echo "Runs by status, same exon sums (all, unique), sjout and AUC files, BigWig file, and same AUC:"
awk -F'\t' 'NR > 1 { d = $9 - $10; if (d < 0) d = -d; n[$3 " " $4 " " $5 " " $6 " " $7 " " $8 " " (d < 1 ? "yes" : "no")]++ } END { for (k in n) print n[k], k }' "${OUTDIR}/check.tsv"

echo "**** Job ends ****"
date
