#!/bin/bash

## Lists the published gene and exon sums files to check (see README.md), in
## processed-data/chr_sums/01_list_files/<set>.tsv: organism, source, project,
## type (gene or exon), and URL or path. The sets are:
## * pilot: the files that code/gencode_latest/17_get_published.sh downloaded
## * published: on the AWS mirror, the M023 gene and exon sums of every mouse
##   project with BigWig files at JHPCE (256 GB, all but 23 projects), and the G026 exon sums of the human projects that are not
##   in SRA (42 GB). The 2020 tables of the human SRA projects are at JHPCE. The
##   20 human SRA projects added later (2.1 GB) are not in the list
## * published_genes: on the AWS mirror, the G026 gene sums of the human projects
##   with per-run files at JHPCE: SRA (2020), GTEx and TCGA (25.9 GB)
## * remade: our new files, for the projects of issue 62 and tranche 4
## * before_fix: the published G026 files of the tranche 4 projects, downloaded by
##   code/human/05_fix_exons/00_download_published.sh
## * remade_2: the new G026 and M023 files of 11_remake.sh
##
## Usage: bash 01_list_files.sh (it takes a few seconds)

set -e -o pipefail
export LC_ALL=C
MAINDIR=$(git rev-parse --show-toplevel)
D="${MAINDIR}/processed-data"
OUTDIR="${D}/chr_sums/01_list_files"
S3="https://recount-opendata.s3.amazonaws.com/recount3/release"
mkdir -p "${OUTDIR}"

from_paths() { # organism source.type_sums.project.annotation.gz
    awk -F/ -v OFS='\t' '{ split($NF, a, "."); sub(/_sums$/, "", a[2]); print ($0 ~ /\.M023\.gz$/ ? "mouse" : "human"), a[1], a[3], a[2], $0 }' | sort
}
find "${D}/gencode_latest/17_compare_published/published" -name "*_sums.*.gz" | from_paths > "${OUTDIR}/pilot.tsv"
{
    find "${D}/mouse/03_sync/01_sync_to_recount3/release" -name "*_sums.*.M023.gz"
    find "${D}/human/05_fix_exons/02_make_exon_sums/release" -name "*_sums.*.G026.gz"
} | from_paths > "${OUTDIR}/remade.tsv"
find "${D}/human/05_fix_exons/published" -name "*_sums.*.G026.gz" | from_paths > "${OUTDIR}/before_fix.tsv"
if [[ -d "${D}/chr_sums/11_remake/release" ]]; then
    find "${D}/chr_sums/11_remake/release" -name "*_sums.*.G026.gz" -o -name "*_sums.*.M023.gz" | from_paths > "${OUTDIR}/remade_2.tsv"
fi
zcat "${D}/gencode_latest/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' -v s3="${S3}" '
    NR == 1 { next }
    { k = $1 OFS $2 OFS $3; n[k]++ }
    END {
        for (k in n) {
            split(k, a, OFS)
            if (a[1] == "human" && a[2] == "sra") continue
            for (i = (a[1] == "mouse" ? 1 : 2); i <= 2; i++) {
                type = (i == 1 ? "gene" : "exon")
                print k, type, s3 "/" a[1] "/data_sources/" a[2] "/" type "_sums/" substr(a[3], length(a[3]) - 1) "/" a[3] "/" a[2] "." type "_sums." a[3] "." (a[1] == "mouse" ? "M023" : "G026") ".gz"
            }
        }
    }' | sort > "${OUTDIR}/published.tsv"
zcat "${D}/gencode_latest/15_list_samples/bigwigs.tsv.gz" | awk -F'\t' -v OFS='\t' -v s3="${S3}" '
    $1 == "human" && $6 == "backup" && !seen[$2, $3]++ {
        print $1, $2, $3, "gene", s3 "/human/data_sources/" $2 "/gene_sums/" substr($3, length($3) - 1) "/" $3 "/" $2 ".gene_sums." $3 ".G026.gz"
    }' | sort > "${OUTDIR}/published_genes.tsv"
for s in pilot published published_genes remade before_fix remade_2; do
    [[ -e "${OUTDIR}/${s}.tsv" ]] || continue
    echo "${s}:"
    cut -f 1,2,4 "${OUTDIR}/${s}.tsv" | sort | uniq -c
done
