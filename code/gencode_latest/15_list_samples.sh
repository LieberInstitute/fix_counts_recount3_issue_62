#!/bin/bash

## gencode_latest_counts_plan.md, phase 2: lists where the BigWig file of every
## sample is, and picks the projects of the pilot. Run it interactively from
## this directory: bash 15_list_samples.sh
##
## Writes, in processed-data/gencode_latest/15_list_samples:
## * bigwigs.tsv.gz: organism, source, project, run, where (a folder with the
##   all.bw or all.bw.zst file, or the all.bw file), from (backup, download or
##   realigned), and sample, the external_id of recount3, which names the
##   columns of the count files. It is the run, except in GTEx, where the
##   recount3 metadata has it (such as GTEX-1117F-0226-SM-5GZZ7.1).
##   The runs of 24_list_damaged.sh have the BigWig files of 26_realign.sh, and
##   the 56 runs of SRP150473 that are not in its published metadata are left out.
##   38 mouse samples of 28 projects are added: they are in the metadata of their
##   projects, but not in the recount_project file of all the mouse samples, that
##   02_bigwig_summary.sh used, nor in the published count files (code/mouse/README.md).
## * pilot.tsv: organism, source, project, samples, reason
set -e -o pipefail
export LC_ALL=C

MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data/gencode_latest"
OUTDIR="${D}/15_list_samples"
REALIGNED="${MAINDIR}/processed-data/mouse/06_realign/04_realign_runs"
HUMAN_REALIGNED="${MAINDIR}/processed-data/human/07_realign/05_realign_SRR3647494"
mkdir -p "${OUTDIR}"

## project, run, external_id of the GTEx samples, matched by rail_id
GTEX="${MAINDIR}/processed-data/human/03_per_run/00_list_samples/samples_gtex.tsv.gz"
S3="https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex/metadata"
if [[ ! -s "${OUTDIR}/gtex_ids.tsv" ]]; then
    for p in $(zcat "${GTEX}" | awk -F'\t' 'NR > 1 { print $1 }' | sort -u); do
        curl -sSf --retry 5 "${S3}/${p: -2}/${p}/gtex.recount_project.${p}.MD.gz" < /dev/null | zcat |
            awk -F'\t' -v OFS='\t' -v p="${p}" '
                NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                { print p, $c["rail_id"], $c["external_id"] }'
    done > "${OUTDIR}/gtex_md.tmp"
    awk -F'\t' -v OFS='\t' 'NR == FNR { id[$1, $2] = $3; next } FNR > 1 {
        if (!(($1, $2) in id) || ($4 != "" && index(id[$1, $2], $4 ".") != 1)) { print "No external_id:", $0 > "/dev/stderr"; exit 1 }
        print $1, $3, id[$1, $2] }' "${OUTDIR}/gtex_md.tmp" <(zcat "${GTEX}") > "${OUTDIR}/gtex_ids.tsv"
    find "${OUTDIR}/gtex_md.tmp" -delete
fi
wc -l "${OUTDIR}/gtex_ids.tsv"

## Changes found by comparing the total coverage of every BigWig file with the
## published recount_qc (23_compare_all_auc.R):
## * damaged files, realigned by 26_realign.sh
## * SRR6329241 was aligned in mouse tranches 5 and 6, with slightly different
##   results, and the published data (recount_qc and BigWig file) are from tranche 6
## * 56 runs of SRP150473 were never in its published metadata or count files
DAMAGED="${D}/24_list_damaged/runs.tsv"
QC="${D}/22_get_recount_qc/mouse/sra.recount_qc.SRP150473.MD.gz"
T6=$(ls -d /dcs04/hansen/data/recount3/mouse_tranche_backups/sra_mouse_v1_6/06/SRP120006/41/SRR6329241/*_att1)
while IFS=$'\t' read -r o p r _; do
    [[ -f "${D}/26_realign/${o}/${p}/${r}/realigned_att0.done" ]] || { echo "Not realigned: ${r}"; exit 1; }
done < "${DAMAGED}"
fix_paths() {
    awk -F'\t' -v OFS='\t' -v d="${D}/26_realign" -v t6="${T6}" '
        FILENAME == ARGV[1] { damaged[$1, $3]; next }
        FILENAME == ARGV[2] { published[$2]; next }
        $3 == "SRP150473" && !($4 in published) { next }
        $4 == "SRR6329241" { $5 = t6 }
        ($1, $4) in damaged { $5 = d "/" $1 "/" $3 "/" $4 "/realigned_att0"; $6 = "realigned" }
        { print }' "${DAMAGED}" <(zcat "${QC}") -
}

{
    echo -e "organism\tsource\tproject\trun\twhere\tfrom\tsample"
    {
        zcat "${D}/02_bigwig_summary/samples.tsv.gz" |
            awk -F'\t' -v OFS='\t' 'NR > 1 && $NF ~ /^BigWig file/ && $4 != "SRR3647494" { print $1, $2, $3, $4, $5, "backup" }'
        ## Its BigWig file was damaged (code/chr_sums/14_check_bigwig.sh)
        [[ -f "${HUMAN_REALIGNED}/realigned_att0.done" ]]
        printf 'human\tsra\tSRP076277\tSRR3647494\t%s\trealigned\n' "${HUMAN_REALIGNED}/realigned_att0"
        cat "${D}"/10_download_bigwigs/status.*.tsv |
            awk -F'\t' -v OFS='\t' '$6 == "ok" { print $1, $2, $3, $4, $7, "download" }'
        awk -F'\t' -v OFS='\t' -v d="${REALIGNED}" 'NR > 1 {
            print "mouse", "sra", $1, $2, d "/" substr($1, length($1) - 1) "/" $1 "/" substr($2, length($2) - 1) "/" $2 "/realigned_att0", "realigned"
        }' "${MAINDIR}/processed-data/mouse/06_realign/10_list_broken_bigwigs/runs.tsv"
        ## Realigned by code/mouse/06_realign/04_realign_runs.sh, or in the backups
        while IFS=$'\t' read -r p r; do
            w="${REALIGNED}/${p: -2}/${p}/${r: -2}/${r}/realigned_att0"
            from=realigned
            if [[ ! -f "${w}.done" ]]; then
                f=$(ls /dcs04/hansen/data/recount3/mouse_tranche_backups/*/"${p: -2}/${p}/${r: -2}/${r}"/*/*.all.bw)
                [[ $(wc -l <<< "${f}") == 1 ]]
                w=$(dirname "${f}")
                from=backup
            fi
            printf 'mouse\tsra\t%s\t%s\t%s\t%s\n' "${p}" "${r}" "${w}" "${from}"
        done < "${OUTDIR}/added.tsv"
    } | fix_paths | sort | awk -F'\t' -v OFS='\t' 'NR == FNR { id[$1, $2] = $3; next }
        { s = $4; if ($2 == "gtex") { s = id[$3, $4]; if (s == "") exit 1 } print $0, s }' "${OUTDIR}/gtex_ids.tsv" -
} | gzip > "${OUTDIR}/bigwigs.tsv.gz"
zcat "${OUTDIR}/bigwigs.tsv.gz" | cut -f1,2,6 | sort | uniq -c
dups=$(zcat "${OUTDIR}/bigwigs.tsv.gz" | cut -f1-4 | uniq -d | wc -l)
[[ "${dups}" == 0 ]] || { echo "${dups} samples listed twice"; exit 1; }

zcat "${OUTDIR}/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' 'NR > 1 { n[$1 OFS $2 OFS $3]++ } END { for (k in n) print k, n[k] }' |
    sort > "${OUTDIR}/projects.tsv"

## The pilot was picked before the 38 samples were added, which changes the sizes of
## the projects
if [[ -s "${OUTDIR}/pilot.tsv" ]]; then echo "Keeping the pilot"; exit 0; fi
{
    while read -r project reason; do
        awk -F'\t' -v OFS='\t' -v p="${project}" -v r="${reason//_/ }" '$3 == p { print $0, r }' "${OUTDIR}/projects.tsv"
    done <<EOF
FALLOPIAN_TUBE GTEx
BLADDER GTEx
CHOL TCGA
DLBC TCGA
SRP178269 largest_human_BigWig_file
SRP101669 large_BigWig_files
SRP041228 large_BigWig_files
SRP133209 has_SRR6757165
SRP131037 has_SRR6496905
SRP149665 small
ERP125124 added_after_2020
SRP427882 added_after_2020
SPORADIC_ALS_EGAD00001006022 ega
TALS_Spinal_Cord_Thoracic TARGET_ALS
BSP1_DLPFC LIBD
ANSWER_ALS_V2 ANSWER_ALS
SRP076710 largest_mouse_BigWig_file
SRP173622 large_BigWig_files
SRP237439 only_has_zst_files
SRP156769 nearly_empty_BigWig_files
SRP201139 nearly_empty_BigWig_files
SRP483183 added_after_2020
SRP002888 realigned
SRP019988 realigned
EOF
    ## 10 SRA projects of 5 to 100 samples of each organism, and 1 with 800 to 1200
    seed() { yes 20261222; }
    for o in human mouse; do
        awk -F'\t' -v o="${o}" '$1 == o && $2 == "sra" && $4 >= 5 && $4 <= 100' "${OUTDIR}/projects.tsv" |
            shuf -n 10 --random-source=<(seed) | sed 's/$/\trandom/'
        awk -F'\t' -v o="${o}" '$1 == o && $2 == "sra" && $4 >= 800 && $4 <= 1200' "${OUTDIR}/projects.tsv" |
            shuf -n 1 --random-source=<(seed) | sed 's/$/\trandom, about 1,000 samples/'
    done
} | awk -F'\t' '!seen[$1, $3]++' | sort > "${OUTDIR}/pilot.rows"
{ echo -e "organism\tsource\tproject\tsamples\treason"; cat "${OUTDIR}/pilot.rows"; } > "${OUTDIR}/pilot.tsv"
find "${OUTDIR}/pilot.rows" -delete
awk -F'\t' 'NR > 1 { n[$1]++; s[$1] += $4 } END { for (k in n) print k, n[k], "projects", s[k], "samples" }' "${OUTDIR}/pilot.tsv"
cat "${OUTDIR}/pilot.tsv"
