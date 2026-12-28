#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=35_low_samples
#SBATCH -c 24
#SBATCH -t 0-02:00:00
#SBATCH -o logs/35_low_samples.txt
#SBATCH -e logs/35_low_samples.txt

## The samples with less than 5% of their coverage on the exons of the new
## annotations (32_check_totals.sh): how much of it is on the ERCC and SIRV spike-ins,
## which have their own files in recount3 and are not in the new annotations.
##
## Writes processed-data/gencode_latest/35_low_samples: spike_ins.bed and low.tsv
## (organism, source, project, sample, total coverage, and the fractions of it on the
## exons, ERCC and SIRV)
##
## Usage: sbatch 35_low_samples.sh, after 30_count_all.sh

set -e -o pipefail
date
module load singularity/3.11.4
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
export OUTDIR="${D}/35_low_samples"
export SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
mkdir -p "${OUTDIR}"

find "${D}/30_count_all/all/checks" -name '*.tsv' -print0 | xargs -0 awk -F'\t' -v OFS='\t' '
    FNR == 1 { f = FILENAME; sub(/.*\//, "", f); split(f, a, "."); next }
    { print a[1], a[2], a[3], $2, $4 }' |
    awk -F'\t' -v OFS='\t' '
        FILENAME != "-" && FNR == 1 { file++ }
        file == 1 && FILENAME != "-" { t[$1, $2, $3, $4] = $5; next }
        FILENAME == "-" { x = t[$1, $2, $3, $4] + 0; if (x > 1e8 && $5 < 0.05 * x) low[$1, $2, $3, $4] = x OFS $5; next }
        ($1, $2, $3, $7) in low { print $1, $2, $3, $7, low[$1, $2, $3, $7], $5 }
    ' <(cat "${D}"/21_all_auc/auc.*.tsv) - <(zcat "${D}/15_list_samples/bigwigs.tsv.gz") > "${OUTDIR}/list.tsv"
wc -l "${OUTDIR}/list.tsv"

## The spike-in exons of the per-run files
f=$(ls "$(awk -F'\t' '$3 == "SRP025982" { print $7; exit }' "${OUTDIR}/list.tsv")"/*.all.exon_bw_count.zst)
zstd -dcq "${f}" | awk -F'\t' -v OFS='\t' '$1 ~ /^(ERCC|SIRV)/ { print $1, $2, $3 }' | sort -u -k1,1 -k2,2n -k3,3n > "${OUTDIR}/spike_ins.bed"
cut -c 1-4 "${OUTDIR}/spike_ins.bed" | sort | uniq -c

one() {
    local f=$7
    [[ ! -d "${f}" ]] || f=$(find "${f}" -maxdepth 1 -name '*.all.bw' -size +0)
    [[ -f "${f}" ]] || { printf '%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\n' "$1" "$2" "$3" "$4" "$5"; return 0; }
    singularity exec -B "${OUTDIR}" -B "$(dirname "${f}")" "${SIF}" /recount-unify/rejoin/megadepth120 "${f}" --annotation "${OUTDIR}/spike_ins.bed" 2> /dev/null < /dev/null |
        awk -F'\t' -v OFS='\t' -v id="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4" -v total="$5" -v new="$6" '
            NF == 4 { s[substr($1, 1, 4)] += $4 }
            END { printf "%s\t%.0f\t%.4f\t%.4f\t%.4f\n", id, total, new / total, s["ERCC"] / total, s["SIRV"] / total }'
}
export -f one
tr '\t' '\n' < "${OUTDIR}/list.tsv" | xargs -d '\n' -P "${SLURM_CPUS_PER_TASK}" -n 7 bash -c 'one "$@"' _ | sort > "${OUTDIR}/low.tsv"
awk -F'\t' '
    $6 == "NA" { na++; next }
    { n++; r = $6 + $7 + $8; k = $1 " " $3; N[k]++; e[k] += $7 + $8; x[k] += $6; if ($7 + $8 > 0.5) { spike++ } else { o[k]++ } }
    END {
        print n " samples, " spike + 0 " with most of the coverage on spike-ins, " na + 0 " not read (only as .zst)"
        for (k in N) printf "%s\t%d samples\texons %.3f\tspike-ins %.3f\tnot mostly spike-ins: %d\n", k, N[k], x[k] / N[k], e[k] / N[k], o[k]
    }' "${OUTDIR}/low.tsv" | sort -t$'\t' -k5,5
date
