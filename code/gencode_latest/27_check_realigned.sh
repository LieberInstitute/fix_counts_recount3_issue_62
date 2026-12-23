#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=20G
#SBATCH --job-name=27_check_realigned
#SBATCH -c 4
#SBATCH -t 0-02:00:00
#SBATCH -o logs/27_check_realigned.%a.txt
#SBATCH -e logs/27_check_realigned.%a.txt

## Compares the outputs of a run realigned by 26_realign.sh (the array task is its
## row in 24_list_damaged/runs.tsv) with its original outputs in the backups, as
## code/human/07_realign/06_check_SRR3647494.sh:
## * the count files, junctions and STAR statistics must be identical
## * megadepth must read the new BigWig files without errors, and they must have the
##   exon sums of the original exon_bw_count files (up to the rounding of the
##   32-bit floats of BigWig files) and the total coverage of bamcount_auc.tsv
## * the same for the original BigWig files, to see which ones are damaged
##
## Writes processed-data/gencode_latest/27_check_realigned/<run>.tsv: organism,
## project, run, check, result
##
## Usage: sbatch --array=<rows> 27_check_realigned.sh

set -e -o pipefail
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
IFS=$'\t' read -r ORGANISM STUDY RUN OLD BYTES < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "${D}/24_list_damaged/runs.tsv")
[[ -n "${RUN}" ]] || { echo "No run in this row"; exit 1; }
if [[ "${ORGANISM}" == human ]]; then GENOME=hg38; else GENOME=grcm38; fi
P="${RUN}!${STUDY}!${GENOME}!sra"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
[[ -f "${D}/26_realign/${ORGANISM}/${STUDY}/${RUN}/realigned_att0.done" ]] || { echo "Not realigned: ${RUN}"; exit 1; }
NEW="${D}/26_realign/${ORGANISM}/${STUDY}/${RUN}/realigned_att0"
OUTDIR="${D}/27_check_realigned"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "${OUTDIR}/tmp.XXXXXX")
trap 'find "${TMP}" -delete' EXIT
same() { if cmp -s "$1" "$2"; then echo identical; else echo different; fi; }

## Sums of a BigWig file, compared with the original exon sums and total coverage
check_bigwig() {
    local which=$1 type=$2 dir=$3 id="${TMP}/$1.$2" errors auc expected status=0
    zstd -dcq "${OLD}/${P}.${type}.exon_bw_count.zst" > "${id}.per_run"
    cut -f 1-3 "${id}.per_run" > "${id}.bed"
    singularity exec -B "${TMP}" -B "${dir}" "${SIF}" /recount-unify/rejoin/megadepth120 "${dir}/${P}.${type}.bw" --annotation "${id}.bed" --sums-only > "${id}.sums" 2> "${id}.log" < /dev/null || status=$?
    errors=$(grep -ci error "${id}.log" || true)
    auc=$( (singularity exec -B "${dir}" "${SIF}" /recount-unify/rejoin/megadepth120 "${dir}/${P}.${type}.bw" 2> "${id}.log2" < /dev/null || true) | awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }')
    expected=$(awk -F'\t' -v n="$([[ ${type} == all ]] && echo ALL || echo UNIQUE)_READS_ALL_BASES" '$1 == n { print $2 }' "${OLD}/${P}.bamcount_auc.tsv")
    if [[ $(wc -l < "${id}.sums") == $(wc -l < "${id}.per_run") ]]; then
        paste "${id}.per_run" "${id}.sums" | awk -F'\t' -v s="${status}" -v e="${errors}" -v a="${auc:-NA}" -v x="${expected}" '
            $4 != $5 { d++; y = $4 - $5; if (y < 0) y = -y; if (y > m) m = y }
            END { printf "exit status %d, %d megadepth errors; %d of %d exons differ (by up to %.0f); total coverage %s, expected %s\n", s, e, d, NR, m, a, x }'
    else
        echo "exit status ${status}, ${errors} megadepth errors; exons not counted ($(wc -l < "${id}.sums") lines); total coverage ${auc:-NA}, expected ${expected}"
    fi
}
for t in all unique; do
    check_bigwig original "${t}" "${OLD}" > "${TMP}/original.${t}.result" &
    check_bigwig new "${t}" "${NEW}" > "${TMP}/new.${t}.result" &
done
wait
for w in original new; do for t in all unique; do [[ -s "${TMP}/${w}.${t}.result" ]] || { echo "No result: ${w} ${t}"; exit 1; }; done; done

stats() {
    grep -E "Number of input reads|Average input read length|Uniquely mapped reads number|Number of splices: Total|Number of reads mapped to multiple loci|Number of reads mapped to too many loci|Number of chimeric reads" "$1" | sed 's/  */ /g'
}
{
    for f in all.exon_bw_count unique.exon_bw_count all.gene_fc_count unique.gene_fc_count all.exon_fc_count unique.exon_fc_count sjout; do
        a="${OLD}/${P}.${f}.zst"
        b="${NEW}/${P}.${f}.zst"
        if [[ ! -s "${a}" || ! -s "${b}" ]]; then echo -e "${f}\tmissing file"; continue; fi
        zstd -dcq "${a}" > "${TMP}/a"
        zstd -dcq "${b}" > "${TMP}/b"
        echo -e "${f}\t$(same "${TMP}/a" "${TMP}/b") ($(wc -l < "${TMP}/b") lines, $(diff "${TMP}/a" "${TMP}/b" | grep -c '^>' || true) differ)"
    done
    echo -e "bamcount_auc.tsv\t$(same "${OLD}/${P}.bamcount_auc.tsv" "${NEW}/${P}.bamcount_auc.tsv")"
    echo -e "bamcount_frag.tsv (sorted)\t$(same <(sort "${OLD}/${P}.bamcount_frag.tsv") <(sort "${NEW}/${P}.bamcount_frag.tsv"))"
    echo -e "align.log statistics\t$(same <(stats "${OLD}/${P}.align.log") <(stats "${NEW}/${P}.align.log"))"
    for w in original new; do for t in all unique; do echo -e "${w} ${t}.bw\t$(cat "${TMP}/${w}.${t}.result")"; done; done
} | awk -v OFS='\t' -v o="${ORGANISM}" -v s="${STUDY}" -v r="${RUN}" '{ print o, s, r, $0 }' > "${TMP}/result.tsv"
mv "${TMP}/result.tsv" "${OUTDIR}/${RUN}.tsv"
cat "${OUTDIR}/${RUN}.tsv"
