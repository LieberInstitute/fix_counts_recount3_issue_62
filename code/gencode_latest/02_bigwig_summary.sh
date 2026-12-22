#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=4G
#SBATCH --job-name=02_bigwig_summary
#SBATCH -c 1
#SBATCH -t 0-01:00:00
#SBATCH -o logs/02_bigwig_summary.txt
#SBATCH -e logs/02_bigwig_summary.txt

## gencode_latest_counts_plan.md, step 1: sums up the BigWig inventory of
## 01_bigwig_inventory.sh. A sample counts as having its BigWig file if its
## all.bw (or all.bw.zst) file is found, is not empty, and starts with the
## BigWig (or zstd) magic number.
##
## Writes, in processed-data/gencode_latest/02_bigwig_summary:
## * samples.tsv.gz: all the per-sample rows, with a status column
## * summary.tsv: samples and projects by organism, source and status
## * missing_by_project.tsv: projects with samples without BigWig files
##
## Usage: sbatch 02_bigwig_summary.sh

set -e

echo "**** Job starts ****"
date

MAINDIR=$(git rev-parse --show-toplevel)
INDIR="${MAINDIR}/processed-data/gencode_latest/01_bigwig_inventory"
OUTDIR="${MAINDIR}/processed-data/gencode_latest/02_bigwig_summary"
mkdir -p "${OUTDIR}"

n_tasks=$(find "${INDIR}" -name "samples.*.tsv" | wc -l)
echo "Inventory files: ${n_tasks}"
[[ "${n_tasks}" == "20" ]] || { echo "Expected 20 inventory files"; exit 1; }

## organism source project run dir all_bw_file all_bw_bytes all_bw_magic attempt_dirs status
awk -F'\t' -v OFS='\t' '
    FNR == 1 { if (NR == 1) print $0, "status"; next }
    {
        if ($5 == "NA") status = "no folder at JHPCE"
        else if ($6 == "NA") status = "no BigWig file"
        else if ($7 == 0) status = "empty BigWig file"
        else if ($8 != "yes") status = "not a BigWig file"
        else if ($6 == "zst") status = "BigWig file (zstd)"
        else status = "BigWig file"
        print $0, status
    }' "${INDIR}"/samples.*.tsv | gzip > "${OUTDIR}/samples.tsv.gz.tmp"
mv "${OUTDIR}/samples.tsv.gz.tmp" "${OUTDIR}/samples.tsv.gz"

n_list=$(wc -l < "${INDIR}/all_samples.tsv")
n_out=$(($(zcat "${OUTDIR}/samples.tsv.gz" | wc -l) - 1))
echo "Samples listed: ${n_list}; samples checked: ${n_out}"
[[ "${n_list}" == "${n_out}" ]] || { echo "Some samples were not checked"; exit 1; }

zcat "${OUTDIR}/samples.tsv.gz" | awk -F'\t' -v OFS='\t' '
    NR > 1 {
        key = $1 "\t" $2 "\t" $10
        n[key]++
        if (!((key "\t" $3) in seen)) { seen[key "\t" $3] = 1; p[key]++ }
        bytes[key] += ($7 == "NA" ? 0 : $7)
    }
    END {
        print "organism", "source", "status", "samples", "projects", "all_bw_gb"
        for (k in n) printf "%s\t%d\t%d\t%.1f\n", k, n[k], p[k], bytes[k] / 1e9
    }' | sort -t$'\t' -k1,1 -k2,2 -k3,3 > "${OUTDIR}/summary.tsv"
cat "${OUTDIR}/summary.tsv"

zcat "${OUTDIR}/samples.tsv.gz" | awk -F'\t' -v OFS='\t' '
    NR > 1 { key = $1 "\t" $2 "\t" $3; n[key]++; if ($10 !~ /^BigWig file/) { m[key]++; s[key "\t" $10]++ } }
    END {
        print "organism", "source", "project", "samples", "without_bigwig", "statuses"
        for (k in m) {
            st = ""
            for (x in s) { split(x, a, "\t"); if (a[1] "\t" a[2] "\t" a[3] == k) st = st (st == "" ? "" : "; ") a[4] ": " s[x] }
            print k, n[k], m[k], st
        }
    }' | sort -t$'\t' -k1,1 -k2,2 -k3,3 > "${OUTDIR}/missing_by_project.tsv"
echo "Projects with samples without BigWig files: $(($(wc -l < "${OUTDIR}/missing_by_project.tsv") - 1))"

echo "**** Job ends ****"
date
