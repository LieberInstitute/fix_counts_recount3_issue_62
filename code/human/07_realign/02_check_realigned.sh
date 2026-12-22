#!/bin/bash

## Compare the realigned outputs of SRR6757165 (01_realign_SRR6757165.sh)
## with its 2020 outputs in the backups:
## * the files used for the counts, which are complete in the backups, must
##   be identical: all and unique exon_bw_count, bamcount_auc.tsv,
##   bamcount_frag.tsv (whose lines come in no fixed order, so sorted first),
##   and the gene and exon featureCounts files
## * the STAR statistics of align.log must be the same
## * sjout: the 2020 file is cut off in chr7 and ends with a glued line, so
##   every line before it must be the same line of the realigned file, and
##   the realigned file has the rest of the junctions (chr8 to chrM)
##
## Writes processed-data/human/07_realign/02_check_realigned/checks.tsv
##
## Usage (from this directory, on a compute node): bash 02_check_realigned.sh

set -e

MAINDIR=$(git rev-parse --show-toplevel)
RUN=SRR6757165
STUDY=SRP133209
P="${RUN}!${STUDY}!hg38!sra"
OLD=$(ls -d /dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_*/09/${STUDY}/65/${RUN}/*_att0)
NEW="${MAINDIR}/processed-data/human/07_realign/01_realign_SRR6757165/realigned_att0"
OUTDIR="${MAINDIR}/processed-data/human/07_realign/02_check_realigned"
mkdir -p "${OUTDIR}"
echo "2020 files: ${OLD}"
echo "Realigned files: ${NEW}"

{
    echo -e "check\tresult"
    for f in all.exon_bw_count.zst unique.exon_bw_count.zst all.gene_fc_count.zst unique.gene_fc_count.zst all.exon_fc_count.zst unique.exon_fc_count.zst; do
        if cmp -s <(zstd -dc "${OLD}/${P}.${f}") <(zstd -dc "${NEW}/${P}.${f}"); then r=identical; else r=different; fi
        echo -e "${f}\t${r} ($(zstd -dc "${NEW}/${P}.${f}" | wc -l) lines)"
    done
    if cmp -s "${OLD}/${P}.bamcount_auc.tsv" "${NEW}/${P}.bamcount_auc.tsv"; then r=identical; else r=different; fi
    echo -e "bamcount_auc.tsv\t${r}"
    if cmp -s <(sort "${OLD}/${P}.bamcount_frag.tsv") <(sort "${NEW}/${P}.bamcount_frag.tsv"); then r=identical; else r=different; fi
    echo -e "bamcount_frag.tsv (sorted)\t${r}"

    ## STAR statistics (Log.final.out part of align.log)
    stats() {
        grep -E "Number of input reads|Average input read length|Uniquely mapped reads number|Number of splices: Total|Number of reads mapped to multiple loci|Number of reads mapped to too many loci|Number of chimeric reads" "$1" | sed 's/  */ /g'
    }
    if diff -q <(stats "${OLD}/${P}.align.log") <(stats "${NEW}/${P}.align.log") > /dev/null; then r=identical; else r=different; fi
    echo -e "align.log statistics\t${r}"

    ## sjout
    n_old=$( (zstd -dc "${OLD}/${P}.sjout.zst" 2> /dev/null || true) | wc -l)
    n_new=$(zstd -dc "${NEW}/${P}.sjout.zst" | wc -l)
    if cmp -s <( (zstd -dc "${OLD}/${P}.sjout.zst" 2> /dev/null || true) | head -n $((n_old - 1))) <(zstd -dc "${NEW}/${P}.sjout.zst" | head -n $((n_old - 1))); then r=identical; else r=different; fi
    echo -e "sjout: first $((n_old - 1)) lines of the 2020 file (all but its glued last line)\t${r}"
    echo -e "sjout: 2020 last line\t$( (zstd -dc "${OLD}/${P}.sjout.zst" 2> /dev/null || true) | tail -n 1 | tr '\t' ' ')"
    echo -e "sjout: realigned line ${n_old}\t$(zstd -dc "${NEW}/${P}.sjout.zst" | sed -n "${n_old}p" | tr '\t' ' ')"
    echo -e "sjout: lines\t2020 ${n_old}, realigned ${n_new}"
    echo -e "sjout: realigned lines and reads (unique + multi) after line $((n_old - 1))\t$(zstd -dc "${NEW}/${P}.sjout.zst" | awk -F'\t' -v n=$((n_old - 1)) 'NR > n { l++; s += $7 + $8 } END { print l, s }')"
    echo -e "sjout: realigned reads (unique + multi) in all lines\t$(zstd -dc "${NEW}/${P}.sjout.zst" | awk -F'\t' '{ s += $7 + $8 } END { print s }')"
    echo -e "sjout: realigned chromosomes after line $((n_old - 1))\t$(zstd -dc "${NEW}/${P}.sjout.zst" | awk -F'\t' -v n=$((n_old - 1)) 'NR > n && !($1 in s) { s[$1]; printf "%s ", $1 }')"
} > "${OUTDIR}/checks.tsv"
cat "${OUTDIR}/checks.tsv"
