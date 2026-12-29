#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=14_add_DGGCL
#SBATCH -c 16
#SBATCH -t 0-04:00:00
#SBATCH -o logs/14_add_DGGCL.txt
#SBATCH -e logs/14_add_DGGCL.txt

## Adds the LIBD project DGGCL to the inputs of the new counts (code/gencode_latest):
## * its recount_qc file, to 22_get_recount_qc
## * the total coverage of its BigWig files, to 21_all_auc/auc.DGGCL.tsv. It has to be
##   the one of recount_qc (bc_auc.all_reads_all_bases)
## * its samples, to 15_list_samples/{bigwigs.tsv.gz,projects.tsv}
## * a new task, the last one, to 29_list_tasks/all.tsv
## and the BigWig files of 12_bigwig_sizes.py: their total coverage, and the one of their
## copies at JHPCE (processed-data/final_checks/12_bigwig_sizes/different_auc.tsv)
##
## Usage: sbatch 14_add_DGGCL.sh, after 13_download_bigwigs.sh; then, in
## code/gencode_latest, sbatch --array=<last task> -J all 30_count_all.sh all

set -e -o pipefail
date
module load singularity/3.11.4
P="$(git rev-parse --show-toplevel)/processed-data"
D="${P}/gencode_latest"
BW="${D}/10_download_bigwigs/bigwigs/human/LIBD/DGGCL"
export SIF="${P}/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
auc() { # file: total coverage and errors
    singularity exec -B "$(dirname "$1")" "${SIF}" /recount-unify/rejoin/megadepth120 "$1" 2> >(grep -ci error >&2) < /dev/null | awk -F'\t' -v OFS='\t' -v f="$1" '$1 == "AUC_ALL_BASES" { printf "%s\t%.0f\n", f, $2 }'
}
export -f auc
cp "${P}/final_checks/11_get_recount_qc/human.LIBD.recount_qc.DGGCL.MD.gz" "${D}/22_get_recount_qc/human/LIBD.recount_qc.DGGCL.MD.gz"
find "${BW}" -name '*.bw' | sort | xargs -d '\n' -n 1 -P 16 bash -c 'auc "$1"' _ 2> /dev/null |
    awk -F'\t' -v OFS='\t' '{ n = split($1, x, "/"); s = x[n]; sub(/^LIBD[.]base_sums[.]DGGCL_/, "", s); sub(/[.]ALL[.]bw$/, "", s); print "human", "LIBD", "DGGCL", s, $2, 0, 0, 0 }' |
    sort > "${D}/21_all_auc/auc.DGGCL.tsv"
awk -F'\t' 'NR == FNR { auc[$4] = $5; next }
    FNR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    { n++; s = $c["external_id"]; if (!(s in auc)) lack++; else if (auc[s] == $c["bc_auc.all_reads_all_bases"]) same++; else print "Other coverage:", s, auc[s], $c["bc_auc.all_reads_all_bases"] }
    END { print n " samples: " same + 0 " with the coverage of recount_qc, " lack + 0 " without BigWig file"; exit !(n == same && n == 263) }' \
    "${D}/21_all_auc/auc.DGGCL.tsv" <(zcat "${D}/22_get_recount_qc/human/LIBD.recount_qc.DGGCL.MD.gz")

L="${D}/15_list_samples"
if ! grep -q DGGCL "${L}/projects.tsv"; then
    { zcat "${L}/bigwigs.tsv.gz"
        cut -f 4 "${D}/21_all_auc/auc.DGGCL.tsv" | awk -v OFS='\t' -v d="${BW}" '{ print "human", "LIBD", "DGGCL", $1, d "/LIBD.base_sums.DGGCL_" $1 ".ALL.bw", "download", $1 }'
    } | gzip > "${L}/bigwigs.tmp"
    mv "${L}/bigwigs.tmp" "${L}/bigwigs.tsv.gz"
    echo -e "human\tLIBD\tDGGCL\t263" >> "${L}/projects.tsv"
    t=$(tail -n +2 "${D}/29_list_tasks/all.tsv" | cut -f 1 | sort -n | tail -n 1)
    echo -e "$((t + 1))\thuman\tLIBD\tDGGCL\t263" >> "${D}/29_list_tasks/all.tsv"
fi
tail -n 1 "${D}/29_list_tasks/all.tsv"

## The 7 files with another size
find "${P}/final_checks/13_download_bigwigs" -name '*.bw' | while read -r f; do
    s=$(basename "${f}" .ALL.bw)
    s=${s#sra.base_sums.}
    w=$(zcat "${L}/bigwigs.tsv.gz" | awk -F'\t' -v s="${s}" '$3 "_" $7 == s { print $5 }')
    l=$(find "${w}" -maxdepth 1 -name '*.all.bw')
    q=$(zcat "${D}"/22_get_recount_qc/*/sra.recount_qc."${s%_*}".MD.gz | awk -F'\t' -v s="${s#*_}" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["external_id"] == s { print $c["bc_auc.all_reads_all_bases"] }')
    echo -e "${s}\t$(auc "${f}" 2> /dev/null | cut -f 2)\t$(auc "${l}" 2> /dev/null | cut -f 2)\t${q}\t${l}"
done > "${P}/final_checks/12_bigwig_sizes/different_auc.tsv"
sed -i '1i sample\tpublic_coverage\tJHPCE_coverage\trecount_qc_coverage\tJHPCE_file' "${P}/final_checks/12_bigwig_sizes/different_auc.tsv"
cat "${P}/final_checks/12_bigwig_sizes/different_auc.tsv"
date
