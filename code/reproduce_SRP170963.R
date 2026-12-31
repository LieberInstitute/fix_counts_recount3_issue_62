## Reproduce the results for SRP170963 with the corrected recount3 files
## https://github.com/LieberInstitute/recount3/issues/62
##
## Install the version of recount3 for Bioconductor 3.24, if needed:
# BiocManager::install("LieberInstitute/recount3@RELEASE_3_24")

suppressPackageStartupMessages(library("recount3"))
packageVersion("recount3")

## Download the corrected gene counts (GENCODE M23) and the sample metadata.
## recount3 replaces the old files if they are in your cache.
rse_gene <- create_rse_manual(
    project = "SRP170963",
    project_home = "data_sources/sra",
    organism = "mouse",
    annotation = "gencode_v23",
    type = "gene"
)
dim(rse_gene)

## Total of the gene counts, and total coverage (AUC), of each run
runs <- data.frame(
    run = colnames(rse_gene),
    genes = colSums(assay(rse_gene, "raw_counts")),
    auc = rse_gene$recount_qc.bc_auc.all_reads_all_bases
)

## Bases sequenced according to ENA
ena <- read.delim(paste0(
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP170963",
    "&result=read_run&fields=run_accession,base_count&format=tsv"
))
runs$ena <- ena$base_count[match(runs$run, ena$run_accession)]
stopifnot(!anyNA(runs))

## Compare the gene counts and the coverage with ENA. The correlation of the
## gene counts was 0.046 with the old file.
round(with(runs, c(
    genes_vs_ena = cor(log10(genes), log10(ena)),
    auc_vs_ena = cor(log10(auc), log10(ena))
)), 3)

## The gene counts of SRR8249477 added up to 619,738,665 in the old file
subset(runs, run == "SRR8249477", select = -run)

## Totals of the project in Gb. The gene counts were 310.5 Gb in the old file.
round(colSums(runs[, c("genes", "auc", "ena")]) / 1e9, 1)

## Runs with gene counts that add up to more than their total coverage
sum(runs$genes > runs$auc)
median(runs$genes / runs$auc)

## Nearly all the difference is from 3 genes that overlap on chr17
rrna <- c("ENSMUSG00000098178.1", "ENSMUSG00000105361.1", "ENSMUSG00000106106.2")
rowRanges(rse_gene)[rrna, c("gene_name", "bp_length")]
round(rowSums(assay(rse_gene, "raw_counts")[rrna, ]) / 1e9, 1)

## The third gene contains the other two, so without them its region is
## counted only once
other <- rrna[1:2]
overlapsAny(
    rowRanges(rse_gene)[other],
    rowRanges(rse_gene)[rrna[3]],
    type = "within",
    ignore.strand = TRUE
)
runs$genes_once <- runs$genes - colSums(assay(rse_gene, "raw_counts")[other, ])
round(sum(runs$genes_once) / 1e9, 1)
subset(runs, genes_once > auc)

## Reproducibility information
options(width = 120)
sessioninfo::session_info()
