## Phase 2 of human_plan.md, fix 4: SRR6496905 (SRP131037) has a blank
## bamcount_auc.tsv (142 null bytes), so its published recount_qc has 0 in
## the 6 bc_auc columns and in intron_sum_% (intron_sum divided by
## bc_auc.all_reads_all_bases). Its BigWig files (all.bw and unique.bw) and
## its all.exon_bw_count file are complete; its unique.exon_bw_count file is
## corrupt partway through.
##
## The 4 values of bamcount_auc.tsv are, for all reads and for unique reads:
## * ALL_BASES: the sum of the coverage over all bases (from all.bw or
##   unique.bw)
## * ANNOTATED_BASES: the sum of the coverage over each exon of the
##   annotation, with overlapping exons counted each time (so it is larger
##   than ALL_BASES); the exon_bw_count files have the coverage of each exon,
##   so this is the sum of their 4th column, or the coverage of the BigWig file
##   summed over the exons of that file
## This checks those definitions on 4 other samples of SRP131037 (computing
## every value both ways where possible), then computes the values of
## SRR6496905: ALL_BASES from its BigWig files, all-reads ANNOTATED_BASES
## from its all.exon_bw_count file and from all.bw, and unique-reads
## ANNOTATED_BASES from unique.bw over the exons of its all.exon_bw_count file.
##
## Then it writes the SRP131037 recount_qc with the 7 values of SRR6496905
## (bc_auc.all_% and bc_auc.unique_% are ANNOTATED_BASES / ALL_BASES * 100,
## and intron_sum_% is intron_sum / bc_auc.all_reads_all_bases * 100, all
## rounded to 2 decimals as in the published file), and checks that, for the
## other samples, those formulas give their published values.
##
## Reads the per-run files in
## /dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_7/37/SRP131037
## and the published sra.recount_qc.SRP131037.MD.gz (downloaded to
## processed-data/human/06_fix_auc/published, not in git).
##
## Writes, to processed-data/human/06_fix_auc/01_auc_from_bigwig/:
## * auc.tsv: the 4 values of each sample: from its bamcount_auc.tsv, the
##   published recount_qc, and computed here
## * release/sra/metadata/37/SRP131037/sra.recount_qc.SRP131037.MD.gz (not in
##   git): the published file with the 7 values of SRR6496905
##
## Run from this directory, on a compute node with 32 GB:
##   module load conda_R/4.6; Rscript 01_auc_from_bigwig.R

library("here")
library("data.table")
library("rtracklayer")
library("sessioninfo")

dir_runs <- "/dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_7/37/SRP131037"
dir_out <- here("processed-data", "human", "06_fix_auc", "01_auc_from_bigwig")
dir.create(dir_out, showWarnings = FALSE)
f_qc <- here("processed-data", "human", "06_fix_auc", "published", "sra.recount_qc.SRP131037.MD.gz")
target <- "SRR6496905"
controls <- c("SRR6496931", "SRR6496874", "SRR6496903", "SRR6496909")

run_file <- function(run, suffix) {
    f <- Sys.glob(file.path(dir_runs, substr(run, nchar(run) - 1, nchar(run)), run, "*", paste0(run, "!SRP131037!hg38!sra.", suffix)))
    stopifnot(length(f) == 1)
    f
}

## Coverage of a BigWig file, over the full length of each chromosome
bw_coverage <- function(f) {
    gr <- import(BigWigFile(f))
    coverage(gr, weight = "score", width = seqlengths(BigWigFile(f))[seqlevels(gr)])
}
## Sum of the coverage over each exon (0 on chromosomes without coverage)
exon_sums <- function(cov, ex) {
    s <- numeric(nrow(ex))
    for (chr in intersect(unique(ex$chr), names(cov))) {
        k <- which(ex$chr == chr)
        s[k] <- viewSums(Views(cov[[chr]], IRanges(ex$start[k] + 1, ex$end[k])))
    }
    s
}
read_exons <- function(f) {
    fread(cmd = paste("zstd -dc", shQuote(f)), header = FALSE, col.names = c("chr", "start", "end", "coverage"), sep = "\t")
}

qc <- fread(f_qc, colClasses = list(character = "external_id"))

auc <- rbindlist(lapply(c(controls, target), function(run) {
    message(Sys.time(), " ", run)
    cov_all <- bw_coverage(run_file(run, "all.bw"))
    cov_uni <- bw_coverage(run_file(run, "unique.bw"))
    ex <- read_exons(run_file(run, "all.exon_bw_count.zst"))
    res <- data.table(
        run = run,
        all_reads_all_bases = sum(as.numeric(sum(cov_all))),
        unique_reads_all_bases = sum(as.numeric(sum(cov_uni))),
        all_reads_annotated_bases_exon_file = sum(as.numeric(ex$coverage)),
        all_reads_annotated_bases_bw = sum(exon_sums(cov_all, ex)),
        unique_reads_annotated_bases_bw = sum(exon_sums(cov_uni, ex))
    )
    if (run != target) {
        ex_u <- read_exons(run_file(run, "unique.exon_bw_count.zst"))
        stopifnot(identical(ex_u[, .(chr, start, end)], ex[, .(chr, start, end)]))
        res[, unique_reads_annotated_bases_exon_file := sum(as.numeric(ex_u$coverage))]
        a <- fread(run_file(run, "bamcount_auc.tsv"), header = FALSE, col.names = c("name", "value"))
        res[, (paste0("auc_file.", tolower(a$name))) := as.list(as.numeric(a$value))]
    }
    q <- qc[external_id == run]
    res[, `:=`(
        qc.all_reads_all_bases = q[["bc_auc.all_reads_all_bases"]],
        qc.all_reads_annotated_bases = q[["bc_auc.all_reads_annotated_bases"]],
        qc.unique_reads_all_bases = q[["bc_auc.unique_reads_all_bases"]],
        qc.unique_reads_annotated_bases = q[["bc_auc.unique_reads_annotated_bases"]]
    )]
    rm(cov_all, cov_uni)
    gc()
    res
}), fill = TRUE)
fwrite(auc, file.path(dir_out, "auc.tsv"), sep = "\t")
print(t(auc))

## The definitions must give the published values of the controls
ctl <- auc[run != target]
stopifnot(
    ctl[, all(all_reads_all_bases == qc.all_reads_all_bases & all_reads_all_bases == auc_file.all_reads_all_bases)],
    ctl[, all(unique_reads_all_bases == qc.unique_reads_all_bases)],
    ctl[, all(all_reads_annotated_bases_exon_file == qc.all_reads_annotated_bases & all_reads_annotated_bases_bw == qc.all_reads_annotated_bases)],
    ctl[, all(unique_reads_annotated_bases_exon_file == qc.unique_reads_annotated_bases & unique_reads_annotated_bases_bw == qc.unique_reads_annotated_bases)]
)
tg <- auc[run == target]
stopifnot(tg$all_reads_annotated_bases_exon_file == tg$all_reads_annotated_bases_bw)
message("The 4 controls match their published values with every definition")

## The formulas of the 3 percentages, on all the other samples
pct <- function(x, y) round(x / y * 100, 2)
other <- qc[external_id != target]
stopifnot(
    other[, all(abs(`bc_auc.all_%` - pct(bc_auc.all_reads_annotated_bases, bc_auc.all_reads_all_bases)) < 0.006)],
    other[, all(abs(`bc_auc.unique_%` - pct(bc_auc.unique_reads_annotated_bases, bc_auc.unique_reads_all_bases)) < 0.006)],
    other[, all(abs(`intron_sum_%` - pct(intron_sum, bc_auc.all_reads_all_bases)) < 0.006)]
)
message("The 3 percentage formulas give the published values of the other ", nrow(other), " samples")

## New recount_qc: the published file with the 7 values of SRR6496905, all
## other lines unchanged
lines <- readLines(gzfile(f_qc))
hdr <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
k <- which(vapply(strsplit(lines, "\t", fixed = TRUE), `[`, character(1), match("external_id", hdr)) == target)
stopifnot(length(k) == 1)
fields <- strsplit(lines[k], "\t", fixed = TRUE)[[1]]
new_values <- c(
    "bc_auc.all_reads_all_bases" = format(tg$all_reads_all_bases, scientific = FALSE),
    "bc_auc.all_reads_annotated_bases" = format(tg$all_reads_annotated_bases_exon_file, scientific = FALSE),
    "bc_auc.unique_reads_all_bases" = format(tg$unique_reads_all_bases, scientific = FALSE),
    "bc_auc.unique_reads_annotated_bases" = format(tg$unique_reads_annotated_bases_bw, scientific = FALSE),
    "bc_auc.all_%" = sprintf("%.2f", pct(tg$all_reads_annotated_bases_exon_file, tg$all_reads_all_bases)),
    "bc_auc.unique_%" = sprintf("%.2f", pct(tg$unique_reads_annotated_bases_bw, tg$unique_reads_all_bases)),
    "intron_sum_%" = sprintf("%.2f", pct(as.numeric(fields[match("intron_sum", hdr)]), tg$all_reads_all_bases))
)
stopifnot(all(names(new_values) %in% hdr), all(fields[match(names(new_values), hdr)] == "0"))
fields[match(names(new_values), hdr)] <- new_values
lines[k] <- paste(fields, collapse = "\t")
print(new_values)

dir_rel <- file.path(dir_out, "release", "sra", "metadata", "37", "SRP131037")
dir.create(dir_rel, recursive = TRUE, showWarnings = FALSE)
f_new <- file.path(dir_rel, "sra.recount_qc.SRP131037.MD.gz")
con <- gzfile(f_new, "w")
writeLines(lines, con)
close(con)

## Read it back: only the 7 values of SRR6496905 differ
a <- fread(f_qc, colClasses = "character")
b <- fread(f_new, colClasses = "character")
stopifnot(identical(dim(a), dim(b)), identical(names(a), names(b)))
d <- which(as.matrix(a) != as.matrix(b), arr.ind = TRUE)
stopifnot(nrow(d) == 7, all(a$external_id[d[, 1]] == target), setequal(names(a)[d[, 2]], names(new_values)))
message("Wrote ", f_new, "; only the 7 values of ", target, " differ from the published file")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
