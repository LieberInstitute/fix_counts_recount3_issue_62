#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=03_time_megadepth
#SBATCH -c 2
#SBATCH -t 0-08:00:00
#SBATCH -o logs/03_time_megadepth.txt
#SBATCH -e logs/03_time_megadepth.txt

## gencode_latest_counts_plan.md, step 2.2 (early version): how long does
## megadepth take to sum a BigWig file over an annotation? This times
## megadepth 1.2.0 (the binary of the recount-unify 1.1.1 image) on the
## all.bw files of 10 samples per source (human sra, gtex and tcga, and mouse
## sra, with all.bw and with all.bw.zst files separately): the samples at the
## 1st, 10th, 25th, 50th, 75th, 90th and 99th percentiles of file size, the
## largest file, and 2 at random. all.bw.zst files are first decompressed to
## the node's local disk, which is timed separately.
##
## Until the v50 and M25 BED files exist, it uses the 2020 disjoint exons
## (exons.w_header.bed.gz: 2,158,139 rows for hg38 and 710,078 for GRCm38),
## run as the reannotation workflow does (--annotation <bed> --sums-only).
## The sums are not kept.
##
## Writes processed-data/gencode_latest/03_time_megadepth/timing.tsv, and
## projection.tsv: the total core hours for all the samples with BigWig files,
## from a linear fit of the time (decompression included) on the file size,
## for each organism, source and kind of file.
##
## Usage: sbatch 03_time_megadepth.sh

set -e

echo "**** Job starts ****"
date
echo "Node: $(hostname)"

MAINDIR=$(git rev-parse --show-toplevel)
SAMPLES="${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary/samples.tsv.gz"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/03_time_megadepth"
SIF="${MAINDIR}/processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif"
BED_HUMAN="${MAINDIR}/processed-data/human/07_realign/00_get_unify_refs/hg38_unify/exons.w_header.bed.gz"
BED_MOUSE="${MAINDIR}/processed-data/mouse/01_setup/02_get_unify_refs/grcm38_unify/exons.w_header.bed.gz"
mkdir -p "${OUTDIR}"

module load singularity/3.11.4
TMP=$(mktemp -d)
trap 'find "${TMP}" -delete' EXIT

zcat "${BED_HUMAN}" | tail -n +2 | cut -f 1-3 > "${TMP}/human.bed"
zcat "${BED_MOUSE}" | tail -n +2 | cut -f 1-3 > "${TMP}/mouse.bed"
echo "BED rows: human $(wc -l < "${TMP}/human.bed"), mouse $(wc -l < "${TMP}/mouse.bed")"

## Pick the samples (columns: organism source project run dir all_bw_file
## all_bw_bytes all_bw_magic attempt_dirs status)
zcat "${SAMPLES}" | awk -F'\t' -v OFS='\t' 'NR > 1 && $10 ~ /^BigWig file/' |
    sort -t$'\t' -k1,1 -k2,2 -k6,6 -k7,7n > "${TMP}/with_bw.tsv"
: > "${TMP}/picked.tsv"
cut -f 1,2,6 "${TMP}/with_bw.tsv" | sort -u > "${TMP}/groups.tsv"
cat "${TMP}/groups.tsv"
while IFS=$'\t' read -r organism source file_type; do
    awk -F'\t' -v o="${organism}" -v s="${source}" -v t="${file_type}" '$1 == o && $2 == s && $6 == t' "${TMP}/with_bw.tsv" > "${TMP}/group.tsv"
    n=$(wc -l < "${TMP}/group.tsv")
    [[ "${n}" -gt 0 ]] || continue
    {
        for q in 0.01 0.10 0.25 0.50 0.75 0.90 0.99; do
            awk -v n="${n}" -v q="${q}" 'BEGIN { i = int(n * q); if (i < 1) i = 1; print i }'
        done
        echo "${n}"
        shuf -n 2 --random-source=<(yes) -i 1-"${n}"
    } | sort -n -u | while read -r i; do sed -n "${i}p" "${TMP}/group.tsv"; done >> "${TMP}/picked.tsv"
done < "${TMP}/groups.tsv"
echo "Samples picked: $(wc -l < "${TMP}/picked.tsv")"

{
    echo -e "organism\tsource\tfile_type\tproject\trun\tfile_bytes\tbed_rows\tdecompress_seconds\tmegadepth_seconds\tseconds\texit_status"
    while IFS=$'\t' read -r organism source project run dir file_type all_bytes rest; do
        bed="${TMP}/${organism}.bed"
        dz=0
        if [[ "${file_type}" == "zst" ]]; then
            start=$(date +%s.%N)
            zstd -dq -f "$(compgen -G "${dir}/*.all.bw.zst" | head -n 1)" -o "${TMP}/sample.all.bw" < /dev/null
            end=$(date +%s.%N)
            dz=$(echo "${end} - ${start}" | bc)
            bw="${TMP}/sample.all.bw"
        else
            bw=$(compgen -G "${dir}/*.all.bw" | head -n 1)
        fi
        start=$(date +%s.%N)
        status=0
        binds=(-B "${TMP}")
        [[ "$(dirname "${bw}")" != "${TMP}" ]] && binds+=(-B "$(dirname "${bw}")")
        singularity exec "${binds[@]}" "${SIF}" /recount-unify/rejoin/megadepth120 \
            "${bw}" --annotation "${bed}" --sums-only < /dev/null > "${TMP}/sums.tsv" 2> "${TMP}/megadepth.log" || status=$?
        end=$(date +%s.%N)
        if [[ "${status}" == "0" && "$(wc -l < "${TMP}/sums.tsv")" != "$(wc -l < "${bed}")" ]]; then
            status=rows
        fi
        md=$(echo "${end} - ${start}" | bc)
        echo -e "${organism}\t${source}\t${file_type}\t${project}\t${run}\t${all_bytes}\t$(wc -l < "${bed}")\t${dz}\t${md}\t$(echo "${dz} + ${md}" | bc)\t${status}"
        rm -f "${TMP}/sample.all.bw"
    done < "${TMP}/picked.tsv"
} > "${OUTDIR}/timing.tsv"
cat "${OUTDIR}/timing.tsv"

module load conda_R/4.6
Rscript - "${OUTDIR}" "${TMP}/with_bw.tsv" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
timing <- read.delim(file.path(args[1], "timing.tsv"))
timing <- timing[timing$exit_status == "0", ]
samples <- read.delim(args[2], header = FALSE)[, c(1, 2, 6, 7)]
colnames(samples) <- c("organism", "source", "file_type", "file_bytes")
key <- function(x) paste(x$organism, x$source, x$file_type)
res <- do.call(rbind, lapply(split(samples, key(samples)), function(s) {
    t <- timing[key(timing) == key(s)[1], ]
    fit <- lm(seconds ~ file_bytes, data = t)
    pred <- pmax(predict(fit, newdata = s), min(t$seconds))
    data.frame(
        organism = s$organism[1],
        source = s$source[1],
        file_type = s$file_type[1],
        samples = nrow(s),
        timed = nrow(t),
        mean_seconds = round(mean(pred), 1),
        core_hours = round(sum(pred) / 3600),
        intercept_seconds = round(coef(fit)[1], 1),
        seconds_per_gb = round(coef(fit)[2] * 1e9, 1),
        r_squared = round(summary(fit)$r.squared, 3)
    )
}))
write.table(res, file.path(args[1], "projection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
cat("Total core hours:", sum(res$core_hours), "\n")
EOF

echo "**** Job ends ****"
date
