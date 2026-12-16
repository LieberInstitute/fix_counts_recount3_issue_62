## Are the wrong published counts of SRP170963 uniformly inflated (same
## log fold changes as the new counts) or scrambled? Andrew Jaffe asked this on
## 2026-12-15 after seeing https://github.com/LieberInstitute/recount3/issues/62.
##
## We compare the published recount3 gene counts of SRP170963 with the new ones
## from code/mouse/03_sync/01_sync_to_recount3.R in 2 ways:
##
## 1. For each gene, across samples: if the published counts were the new ones
##    times a factor, the ratio published / new would be the same for all
##    samples, and the published and new counts would have a Spearman
##    correlation of 1.
## 2. A differential expression analysis of TREM2 knockout versus wild type
##    microglia (the study design, adjusting for the sorting gate) with
##    limma-voom, using the same samples and genes for both sets of counts.
##
## Usage: Rscript 01_published_vs_new.R

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading large tables fast
library("recount3") ## for the published files and the sample metadata
library("rtracklayer") ## for the gene annotation
library("edgeR") ## for filtering lowly expressed genes and normalizing
library("limma") ## for the differential expression analysis
library("ggplot2") ## for the plots
library("sessioninfo") ## for reproducibility information

project <- "SRP170963"
lo <- substr(project, nchar(project) - 1, nchar(project))

## Define & create the output directories
dir_new <- here(
    "processed-data", "mouse", "03_sync", "01_sync_to_recount3", "release",
    "mouse", "data_sources", "sra", "gene_sums", lo, project
)
dir_out <- here("processed-data", "mouse", "04_explore", "01_published_vs_new")
dir_plots <- here("plots", "mouse", "04_explore", "01_published_vs_new")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_plots, showWarnings = FALSE, recursive = TRUE)

## Read the gene sums with recount3, which drops the "##" header lines
url_published <- locate_url(project, "data_sources/sra", type = "gene", organism = "mouse")
published <- recount3:::read_counts(file_retrieve(url_published))
new <- recount3:::read_counts(file.path(dir_new, basename(url_published)))
message("Published: ", nrow(published), " genes x ", ncol(published), " samples")
message("New: ", nrow(new), " genes x ", ncol(new), " samples")

## Use the samples in both files (the published file lacks SRR8249435)
samples <- intersect(colnames(new), colnames(published))
stopifnot(identical(rownames(new), rownames(published)))
published <- as.matrix(published[, samples])
new <- as.matrix(new[, samples])
storage.mode(published) <- "double"
storage.mode(new) <- "double"

## Chromosome of each gene
genes <- import(file_retrieve(locate_url_ann(type = "gene", organism = "mouse")))
chr <- as.character(seqnames(genes))[match(rownames(new), genes$gene_id)]
stopifnot(!anyNA(chr))
## Chromosomes in alphabetical order, as in the unifier files
chr_levels <- sort(unique(chr))

## 1. Compare each gene across samples
differs <- rowSums(published != new) > 0
message("Genes with different counts in at least one sample: ", sum(differs), " of ", nrow(new))
log_ratio <- log2((published + 1) / (new + 1))
per_gene <- data.table(
    gene_id = rownames(new),
    chr = factor(chr, levels = chr_levels),
    differs = differs,
    n_samples_different = rowSums(published != new),
    mean_new = rowMeans(new),
    mean_published = rowMeans(published),
    sd_log2_ratio = apply(log_ratio, 1, sd),
    spearman = vapply(seq_len(nrow(new)), function(i) {
        if (sd(new[i, ]) == 0 || sd(published[i, ]) == 0) {
            return(NA_real_)
        }
        cor(new[i, ], published[i, ], method = "spearman")
    }, numeric(1))
)
fwrite(per_gene, file.path(dir_out, "per_gene.tsv"), sep = "\t")

per_chr <- per_gene[, .(
    n_genes = .N,
    n_genes_different = sum(differs),
    median_spearman_different = median(spearman[differs], na.rm = TRUE),
    median_sd_log2_ratio_different = median(sd_log2_ratio[differs]),
    total_published_over_new = sum(mean_published) / sum(mean_new)
), by = chr][order(chr)]
fwrite(per_chr, file.path(dir_out, "per_chromosome.tsv"), sep = "\t")
print(per_chr)

## 2. Differential expression: TREM2 knockout versus wild type
md <- as.data.frame(read_metadata(file_retrieve(
    locate_url(project, "data_sources/sra", organism = "mouse")
)))
md <- md[match(samples, md$external_id), ]
attr_value <- function(key) {
    vapply(strsplit(md$sra.sample_attributes, "|", fixed = TRUE), function(x) {
        y <- grep(paste0("^", key, ";;"), x, value = TRUE)
        if (length(y) == 0) NA_character_ else sub(".*;;", "", y[1])
    }, character(1))
}
md$genotype <- factor(attr_value("genotype"), levels = c("wild type", "TREM2_KO"))
md$gate <- factor(attr_value("gate"))
md$qc_pass <- attr_value("qc_all_3_criteria") == "Y"
keep_samples <- md$qc_pass & !is.na(md$genotype) & !is.na(md$gate)
message("Samples for differential expression: ", sum(keep_samples))
print(table(md$genotype[keep_samples], md$gate[keep_samples]))

## recount3 counts are base-pair coverage: divide by the average mapped read
## length to get read counts, like recount3::compute_read_counts()
read_counts <- function(x) {
    round(sweep(x[, keep_samples], 2, md$recount_qc.star.average_mapped_length[keep_samples], "/"))
}
design <- model.matrix(~ genotype + gate, data = md[keep_samples, ])

## Use the same genes for both sets of counts: those expressed with the new
## counts
dge_new <- DGEList(read_counts(new))
keep_genes <- filterByExpr(dge_new, design = design)
message("Genes for differential expression: ", sum(keep_genes))

run_de <- function(counts) {
    dge <- DGEList(counts[keep_genes, ])
    dge <- calcNormFactors(dge)
    fit <- eBayes(lmFit(voom(dge, design), design))
    topTable(fit, coef = "genotypeTREM2_KO", number = Inf, sort.by = "none")
}
de_new <- run_de(read_counts(new))
de_published <- run_de(read_counts(published))

de <- data.table(
    gene_id = rownames(de_new),
    chr = factor(chr[keep_genes], levels = chr_levels),
    differs = differs[keep_genes],
    logFC_new = de_new$logFC,
    logFC_published = de_published$logFC,
    adj.P.Val_new = de_new$adj.P.Val,
    adj.P.Val_published = de_published$adj.P.Val
)
fwrite(de, file.path(dir_out, "de_trem2_ko_vs_wt.tsv"), sep = "\t")

de_summary <- de[, .(
    n_genes = .N,
    cor_logFC = cor(logFC_new, logFC_published),
    n_de_new = sum(adj.P.Val_new < 0.05),
    n_de_published = sum(adj.P.Val_published < 0.05),
    n_de_both = sum(adj.P.Val_new < 0.05 & adj.P.Val_published < 0.05)
), by = .(counts_differ = differs)]
fwrite(de_summary, file.path(dir_out, "de_summary.tsv"), sep = "\t")
print(de_summary)

## Plots
pdf(file.path(dir_plots, "published_vs_new.pdf"), width = 8, height = 6)
print(
    ggplot(per_gene[differs == TRUE], aes(x = chr, y = spearman)) +
        geom_boxplot(outlier.size = 0.3) +
        labs(
            x = "Chromosome",
            y = "Spearman correlation across samples",
            title = paste(project, "genes with different published counts")
        ) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
)
print(
    ggplot(de, aes(x = logFC_new, y = logFC_published, colour = differs)) +
        geom_point(size = 0.4, alpha = 0.5) +
        geom_abline(linetype = "dashed") +
        labs(
            x = "log2 fold change with the new counts",
            y = "log2 fold change with the published counts",
            colour = "Published counts\ndiffer",
            title = paste(project, "TREM2 knockout vs wild type")
        ) +
        theme_bw()
)
dev.off()

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
