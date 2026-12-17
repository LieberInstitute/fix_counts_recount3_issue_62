## Step 1.3 of human_plan.md: compare the published chrM G026 gene and exon
## sums of every sample (01_chrM_counts.sh) with the same sums rebuilt from
## the chrM disjoint exons of its per-run all.exon_bw_count file:
## * a gene sum is the sum of the coverage of the disjoint exons of the gene
##   (monorail-external/hg38_unify/disjoint2exons2genes.bed, G026 genes),
##   matched by coordinates and strand (the disjoint exons are disjoint within
##   each strand only);
## * an exon sum (exon id chromosome|start_1base|end_1base|strand) is the sum
##   of the coverage of the disjoint exons of the same strand inside the exon.
## A shift of samples or of rows in the published files, as for mouse, would
## make them differ. The projects without per-run files at JHPCE (the SRA
## projects added after 2020, LIBD, ega, ANSWER_ALS and TARGET_ALS) were not
## streamed (skipped.<task>.tsv); their number is in summary.tsv, with
## samples NA. Samples of the other projects without per-run files are
## listed as such.
##
## Writes, to processed-data/human/04_chrM/02_compare_chrM/:
## * samples.tsv.gz: one row per published sample with its status:
##   "match" (all its chrM gene and exon sums equal the rebuilt ones, for at
##   least one of its complete attempts), "differ", or "no per-run files";
##   with the number of genes and exons compared and equal.
## * differences.tsv.gz: the gene and exon sums that differ, for the samples
##   that do not match.
## * summary.tsv: the number of samples and projects by source and status.
##
## Run it after all the tasks of 01_chrM_counts.sh, from this directory:
##   Rscript 02_compare_chrM.R (or Rscript 02_compare_chrM.R test, for the
##   results of a test run of 01_chrM_counts.sh)
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and summarizing the tables
library("sessioninfo") ## for reproducibility information

suffix <- commandArgs(trailingOnly = TRUE)[1]
dir_in <- here("processed-data", "human", "04_chrM", "01_chrM_counts")
dir_out <- here("processed-data", "human", "04_chrM", if (is.na(suffix)) "02_compare_chrM" else paste0("02_compare_chrM_", suffix))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
pattern <- if (is.na(suffix)) "[0-9]+" else suffix

read_all <- function(prefix) {
    f <- list.files(dir_in, pattern = paste0("^", prefix, "\\.", pattern, "\\.tsv(\\.gz)?$"), full.names = TRUE)
    if (is.na(suffix)) stopifnot(length(f) == 100)
    rbindlist(lapply(f, function(x) {
        d <- fread(x, colClasses = list(character = "project"))
        for (j in intersect(names(d), c("count", "coverage"))) set(d, j = j, value = as.numeric(d[[j]]))
        d
    }))
}
files <- read_all("files")
message("Published files: ", nrow(files))
print(files[, .N, by = .(type, status)])
stopifnot(all(files$status == "0:0"))
pub_genes <- read_all("published_genes")
pub_exons <- read_all("published_exons")
per_run <- read_all("per_run")
attempts <- read_all("attempts")
message("Published chrM gene values: ", nrow(pub_genes), ", exon values: ", nrow(pub_exons), ", per-run chrM rows: ", nrow(per_run))

## Published sample ids to runs: the GTEx files use the external id
## (sample id with .1, .2 or .3), and the runs of 01_scan_runs.sh are the
## SRA run accession or, without one, the sample id (00_list_samples_gtex.sh)
gtex <- fread(here("raw-data", "recount3", "gtex_monorail_output", "gtexv2.samples.tsv"),
    select = c("external_id", "run_acc", "SAMPID"), colClasses = "character"
)
gtex[, run := fifelse(is.na(run_acc) | run_acc == "" | run_acc == "NA", SAMPID, run_acc)]
add_run <- function(x) {
    x[, run := sample]
    x[file_source == "gtex", run := gtex$run[match(sample, gtex$external_id)]]
    stopifnot(!anyNA(x$run))
    x
}
pub_genes <- add_run(pub_genes)
pub_exons <- add_run(pub_exons)

## Rebuilt gene sums
map <- fread(here("raw-data", "recount3", "monorail-external", "hg38_unify", "disjoint2exons2genes.bed"),
    header = FALSE, select = c(1:3, 6, 10), col.names = c("chromosome", "start", "end", "strand", "gene")
)[chromosome == "chrM" & grepl("\\.G026$", gene)]
map[, gene_id := sub("\\.G026$", "", gene)]
map <- unique(map[, .(start, end, strand, gene_id)])
genes_new <- merge(per_run, map, by = c("start", "end", "strand"), allow.cartesian = TRUE)[,
    .(new = sum(coverage)),
    by = .(project, run, backup_dir, attempt, gene_id)
]

## Rebuilt exon sums: disjoint exons inside each published exon
exons <- unique(pub_exons[, .(exon_id)])
exons[, c("chromosome", "start1", "end1", "strand") := tstrsplit(exon_id, "|", fixed = TRUE)]
exons[, `:=`(start0 = as.integer(start1) - 1L, end1 = as.integer(end1))]
disjoint <- unique(per_run[, .(start, end, strand)])
exon_map <- exons[, disjoint[start >= start0 & end <= end1 & strand == .BY$strand, .(start, end)], by = .(exon_id, strand)]
exons_new <- merge(per_run, exon_map, by = c("start", "end", "strand"), allow.cartesian = TRUE)[,
    .(new = sum(coverage)),
    by = .(project, run, backup_dir, attempt, exon_id)
]

## Compare, by attempt (an attempt read without chrM rows, from an empty exon
## file, has rebuilt sums of 0)
keys <- c("project", "run", "backup_dir", "attempt")
cmp_genes <- merge(merge(pub_genes, attempts, by = c("project", "run"), allow.cartesian = TRUE),
    genes_new, by = c(keys, "gene_id"), all.x = TRUE)
cmp_exons <- merge(merge(pub_exons, attempts, by = c("project", "run"), allow.cartesian = TRUE),
    exons_new, by = c(keys, "exon_id"), all.x = TRUE)
cmp_genes[is.na(new), new := 0]
cmp_exons[is.na(new), new := 0]
by_attempt <- merge(
    cmp_genes[, .(n_genes = .N, genes_equal = sum(count == new)), by = .(project, run, backup_dir, attempt)],
    cmp_exons[, .(n_exons = .N, exons_equal = sum(count == new)), by = .(project, run, backup_dir, attempt)],
    by = c("project", "run", "backup_dir", "attempt"), all = TRUE
)
by_attempt[, match := n_genes == genes_equal & n_exons == exons_equal & n_genes > 0 & n_exons > 0]

## By sample
samples <- unique(pub_genes[, .(project, file_source, sample, run)])
best <- by_attempt[order(-match, -(genes_equal + exons_equal))][, .SD[1], by = .(project, run)]
samples <- merge(samples, best, by = c("project", "run"), all.x = TRUE, sort = FALSE)
samples[, n_attempts := by_attempt[samples, on = .(project, run), .N, by = .EACHI]$N]
samples[, status := fcase(is.na(match), "no per-run files", match, "match", default = "differ")]
fwrite(samples, file.path(dir_out, "samples.tsv.gz"), sep = "\t")

skipped <- read_all("skipped")
skipped[, status := "project not streamed, no per-run files"]
summary_status <- rbind(
    samples[, .(samples = .N, projects = uniqueN(project)), by = .(file_source, status)],
    skipped[, .(samples = NA_integer_, projects = .N), by = .(file_source, status)]
)[order(file_source, status)]
fwrite(summary_status, file.path(dir_out, "summary.tsv"), sep = "\t")
print(summary_status)

differ <- samples[status == "differ", .(project, run, backup_dir, attempt)]
differences <- rbind(
    cmp_genes[differ, on = .(project, run, backup_dir, attempt), nomatch = NULL][count != new, .(project, run, attempt, feature = gene_id, published = count, rebuilt = new)],
    cmp_exons[differ, on = .(project, run, backup_dir, attempt), nomatch = NULL][count != new, .(project, run, attempt, feature = exon_id, published = count, rebuilt = new)]
)
fwrite(differences, file.path(dir_out, "differences.tsv.gz"), sep = "\t")
message("Samples that differ: ", nrow(differ), " in ", uniqueN(differ$project), " projects; differing values: ", nrow(differences))
print(head(differences, 20))

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
