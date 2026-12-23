#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=20G
#SBATCH --job-name=06_check_SRR3647494
#SBATCH -c 4
#SBATCH -t 0-01:00:00
#SBATCH -o logs/06_check_SRR3647494.txt
#SBATCH -e logs/06_check_SRR3647494.txt

## Compare the realigned outputs of SRR3647494 (05_realign_SRR3647494.sh) with its
## 2019 outputs in the backups:
## * the count files, junctions and STAR statistics, which are complete in the
##   backups, must be identical
## * the new BigWig files must be read by megadepth without errors, and have the
##   exon sums of the 2019 exon_bw_count files (up to the rounding of the 32-bit
##   floats of BigWig files) and the total coverage of bamcount_auc.tsv
## * the same for the 2019 BigWig files, to see which ones are damaged
##
## Writes processed-data/human/07_realign/06_check_SRR3647494/checks.tsv
##
## Usage: sbatch 06_check_SRR3647494.sh

set -e -o pipefail
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
RUN=SRR3647494
STUDY=SRP076277
P="${RUN}!${STUDY}!hg38!sra"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
OLD=/dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_7/77/SRP076277/94/SRR3647494/sra_human_v3_71_in8111_att0
NEW="${MAINDIR}/processed-data/human/07_realign/05_realign_SRR3647494/realigned_att0"
OUTDIR="${MAINDIR}/processed-data/human/07_realign/06_check_SRR3647494"
mkdir -p "${OUTDIR}"
TMP=$(mktemp -d "${OUTDIR}/tmp.XXXXXX")
same() { if cmp -s "$1" "$2"; then echo identical; else echo different; fi; }

## Sums of a BigWig file, compared with the exon sums and the total coverage of 2019
check_bigwig() {
    local which=$1 type=$2 dir=$3 id="${TMP}/$1.$2" errors auc expected
    zstd -dcq "${OLD}/${P}.${type}.exon_bw_count.zst" > "${id}.per_run"
    cut -f 1-3 "${id}.per_run" > "${id}.bed"
    singularity exec -B "${TMP}" -B "${dir}" "${SIF}" /recount-unify/rejoin/megadepth120 "${dir}/${P}.${type}.bw" --annotation "${id}.bed" --sums-only > "${id}.sums" 2> "${id}.log" < /dev/null
    errors=$(grep -ci error "${id}.log" || true)
    auc=$( (singularity exec -B "${dir}" "${SIF}" /recount-unify/rejoin/megadepth120 "${dir}/${P}.${type}.bw" 2> "${id}.log2" < /dev/null || true) | awk -F'\t' '$1 == "AUC_ALL_BASES" { printf "%.0f", $2 }')
    expected=$(awk -F'\t' -v n="$([[ ${type} == all ]] && echo ALL || echo UNIQUE)_READS_ALL_BASES" '$1 == n { print $2 }' "${OLD}/${P}.bamcount_auc.tsv")
    paste "${id}.per_run" "${id}.sums" | awk -F'\t' -v w="${which}" -v t="${type}" -v e="${errors}" -v a="${auc}" -v x="${expected}" '
        $4 != $5 { d++; y = $4 - $5; if (y < 0) y = -y; if (y > m) m = y }
        END { printf "%s %s.bw\t%d megadepth errors; %d of %d exons differ (by up to %.0f); total coverage %s, expected %s\n", w, t, e, d, NR, m, a, x }'
}
for w in 2019 new; do
    for t in all unique; do
        check_bigwig "${w}" "${t}" "$([[ ${w} == new ]] && echo "${NEW}" || echo "${OLD}")" > "${TMP}/${w}.${t}.result" &
    done
done
wait

{
    echo -e "check\tresult"
    for f in all.exon_bw_count unique.exon_bw_count all.gene_fc_count unique.gene_fc_count all.exon_fc_count unique.exon_fc_count sjout; do
        echo -e "${f}.zst\t$(same <(zstd -dcq "${OLD}/${P}.${f}.zst") <(zstd -dcq "${NEW}/${P}.${f}.zst")) ($(zstd -dcq "${NEW}/${P}.${f}.zst" | wc -l) lines)"
    done
    echo -e "bamcount_auc.tsv\t$(same "${OLD}/${P}.bamcount_auc.tsv" "${NEW}/${P}.bamcount_auc.tsv")"
    echo -e "bamcount_frag.tsv (sorted)\t$(same <(sort "${OLD}/${P}.bamcount_frag.tsv") <(sort "${NEW}/${P}.bamcount_frag.tsv"))"
    stats() {
        grep -E "Number of input reads|Average input read length|Uniquely mapped reads number|Number of splices: Total|Number of reads mapped to multiple loci|Number of reads mapped to too many loci|Number of chimeric reads" "$1" | sed 's/  */ /g'
    }
    echo -e "align.log statistics\t$(same <(stats "${OLD}/${P}.align.log") <(stats "${NEW}/${P}.align.log"))"
    cat "${TMP}"/{2019,new}.{all,unique}.result
    echo -e "size of all.bw\t2019 $(stat -c %s "${OLD}/${P}.all.bw"), new $(stat -c %s "${NEW}/${P}.all.bw")"
    echo -e "size of unique.bw\t2019 $(stat -c %s "${OLD}/${P}.unique.bw"), new $(stat -c %s "${NEW}/${P}.unique.bw")"
} > "${OUTDIR}/checks.tsv"
find "${TMP}" -delete
cat "${OUTDIR}/checks.tsv"
