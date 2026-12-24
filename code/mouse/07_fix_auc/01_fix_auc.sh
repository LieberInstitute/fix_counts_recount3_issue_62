#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=16G
#SBATCH --job-name=01_fix_auc
#SBATCH -c 4
#SBATCH -t 0-01:00:00
#SBATCH -o logs/01_fix_auc.txt
#SBATCH -e logs/01_fix_auc.txt

## SRR7334195 (SRP150473) has an empty bamcount_auc.tsv, so its published recount_qc
## has 0 in the bc_auc columns (found by code/gencode_latest/23_compare_all_auc.R).
## The same problem as the human SRR6496905 (code/human/06_fix_auc), but its BigWig
## and exon files are complete.
##
## Computes the 4 values of bamcount_auc.tsv, with the definitions that
## code/human/06_fix_auc/01_auc_from_bigwig.R checked: ALL_BASES is the coverage of
## the BigWig file, and ANNOTATED_BASES the sum of the exon_bw_count file. Also for 4
## other samples of the project, which must give their published values. Then
## 01_fix_auc.R writes the new recount_qc file.
##
## Writes processed-data/mouse/07_fix_auc/01_fix_auc/auc.tsv and release (not in git)
##
## Usage: sbatch 01_fix_auc.sh

set -e -o pipefail
date
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
P=/dcs04/hansen/data/recount3/mouse_tranche_backups/sra_mouse_v1_3/73/SRP150473
OUTDIR="${MAINDIR}/processed-data/mouse/07_fix_auc/01_fix_auc"
mkdir -p "${OUTDIR}"
{
    echo -e "run\tall_reads_all_bases\tall_reads_annotated_bases\tunique_reads_all_bases\tunique_reads_annotated_bases"
    for run in SRR7334195 SRR7326635 SRR7319229 SRR7313601 SRR7334196; do
        row="${run}"
        for t in all unique; do
            bw=$(ls "${P}/${run: -2}/${run}"/*/"${run}!SRP150473!grcm38!sra.${t}.bw")
            [[ $(wc -l <<< "${bw}") == 1 ]]
            a=$(singularity exec -B "${bw%/*}" "${SIF}" /recount-unify/rejoin/megadepth120 "${bw}" 2> /dev/null < /dev/null | awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }')
            e=$(zstd -dcq "${bw%.bw}.exon_bw_count.zst" | awk -F'\t' '{ s += $4 } END { printf "%.0f", s }')
            row="${row}\t${a}\t${e}"
        done
        echo -e "${row}"
    done
} > "${OUTDIR}/auc.tsv"
cat "${OUTDIR}/auc.tsv"
module load conda_R/4.6
Rscript 01_fix_auc.R
date
