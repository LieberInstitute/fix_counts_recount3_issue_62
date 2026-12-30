## Checks that recount3 1.24.23 downloads again the files that changed, with the old files of
## SRP001983 that were in Leo's cache since 2026-12-15 or before. They are copied to a new
## cache, so the original one does not change. Then it loads the gene counts of GENCODE M23
## (corrected) and M25 (new) from the public files.
##
## Usage, in the main folder of this repository, on the computer that has the old files:
##   Rscript code/release/13_test_old_cache.R <folder for the new cache>

suppressMessages({library(recount3); library(BiocFileCache)}); cat("recount3", format(packageVersion("recount3")), "\n")
src <- tools::R_user_dir("recount3", "cache"); m <- read.delim(gzfile("release/manifest.tsv.gz"))
b0 <- "http://duffel.rail.bio/recount3/mouse/data_sources/sra/"
p <- c("gene_sums/83/SRP001983/sra.gene_sums.SRP001983.M023.gz", "metadata/83/SRP001983/sra.recount_qc.SRP001983.MD.gz", "metadata/sra.recount_project.MD.gz")
con <- DBI::dbConnect(RSQLite::SQLite(), file.path(src, "BiocFileCache.sqlite"), flags = RSQLite::SQLITE_RO); idx <- DBI::dbGetQuery(con, "select rname, rpath from resource"); DBI::dbDisconnect(con)
bfc <- BiocFileCache(commandArgs(TRUE)[1], ask = FALSE)
for (x in p) {
    old <- file.path(src, idx$rpath[idx$rname == paste0(b0, x)]); stopifnot(length(old) == 1, file.exists(old))
    id <- names(bfcadd(bfc, paste0(b0, x), rtype = "web", download = FALSE)); file.copy(old, bfcinfo(bfc, id)$rpath, copy.date = TRUE, overwrite = TRUE)
}
md5 <- function() sapply(p, function(x) tools::md5sum(bfcinfo(bfc)$rpath[match(paste0(b0, x), bfcinfo(bfc)$rname)]) == m$md5[match(paste0("mouse/data_sources/sra/", x), m$path)])
cat("cached files that are the corrected ones, before:", md5(), "\n")
oldg <- read_counts(bfcinfo(bfc)$rpath[1])
pr <- available_projects("mouse", bfc = bfc); i <- pr[pr$project == "SRP001983", ]
r <- list(M023 = create_rse(i, annotation = "gencode_v23", bfc = bfc), M025 = create_rse(i, annotation = "gencode_v25", bfc = bfc))
cat("cached files that are the corrected ones, after:", md5(), "\n")
print(data.frame(old = colSums(oldg)[colnames(r$M023)], M023 = colSums(assay(r$M023, "raw_counts")), M025 = colSums(assay(r$M025, "raw_counts")), auc = r$M023$recount_qc.bc_auc.all_reads_annotated_bases), row.names = FALSE)
print(sapply(r, dim)); inf <- bfcinfo(bfc); k <- sub(".*recount3/", "", inf$rname); print(data.frame(k, ok = unname(tools::md5sum(inf$rpath)) == m$md5[match(k, m$path)]))
msg <- capture.output(create_rse(i, annotation = "gencode_v23", bfc = bfc), type = "message"); cat("Second time, downloads again:", any(grepl("has changed", msg)), "\n")
