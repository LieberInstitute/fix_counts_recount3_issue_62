## Phase 2 of human_plan.md: write the exon sums of the 6 annotations of a
## tranche 4 project with each sample's own column of the 2020 unifier table
## (01_split_rejoined4.sh), in the layout of the published files: the same 2
## "##" lines, the same rows (exon ids, repeated ones included) in the same
## order, and the same sample columns in the same order. The values are copied
## as text, so they keep the published number format.
##
## Rows with the same exon id always have the same values in the published
## files (human_plan.md), so each row gets the values of its exon id.
##
## Pilot mode (the published exon files of the project are in
## processed-data/human/04_chrM/05_other_annotations/published): the layout
## comes from the project's own published files, and every new file is
## compared with the published one, value by value.
##
## Writes, under processed-data/human/05_fix_exons/02_make_exon_sums/:
## * release/human/data_sources/sra/exon_sums/<lo>/<project>/sra.exon_sums.<project>.<annotation>.gz
##   (not in git)
## * comparisons/<project>.tsv: for each annotation and sample, the rows, the
##   rows whose value changed, and whether the sample was affected (status
##   "differ" in 04_tranche4_shift/columns.tsv.gz).
##
## Usage: Rscript 02_make_exon_sums.R SRP150244

library("here")
library("data.table")
library("sessioninfo")

project <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(project))
annotations <- c("G026", "G029", "F006", "R109", "ERCC", "SIRV")
lo <- substr(project, nchar(project) - 1, nchar(project))
dir_pub <- here("processed-data", "human", "04_chrM", "05_other_annotations", "published")
dir_out <- here("processed-data", "human", "05_fix_exons", "02_make_exon_sums")
dir_rel <- file.path(dir_out, "release", "human", "data_sources", "sra", "exon_sums", lo, project)
dir.create(dir_rel, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_out, "comparisons"), showWarnings = FALSE)

cols <- fread(here("processed-data", "human", "04_chrM", "04_tranche4_shift", "columns.tsv.gz"))[project == get("project", envir = globalenv())]
## All values as text
u <- fread(here("processed-data", "human", "05_fix_exons", "01_split_rejoined4", paste0(project, ".tsv.gz")),
    colClasses = "character", sep = "\t")
setnames(u, 1, "exon_id")
stopifnot(!anyDuplicated(u$exon_id), setequal(names(u)[-1], cols$run))
message(project, ": unifier rows ", nrow(u), ", samples ", ncol(u) - 1, " (affected ", sum(cols$status == "differ"), ")")

res <- rbindlist(lapply(annotations, function(a) {
    f_pub <- file.path(dir_pub, paste0("sra.exon_sums.", project, ".", a, ".gz"))
    stopifnot(file.exists(f_pub))
    hdr <- readLines(gzfile(f_pub), n = 3)
    stopifnot(startsWith(hdr[1:2], "##"), startsWith(hdr[3], "chromosome|start_1base|end_1base|strand"))
    p <- fread(f_pub, skip = 2, colClasses = "character", sep = "\t")
    setnames(p, 1, "exon_id")
    samples <- names(p)[-1]
    stopifnot(setequal(samples, cols$run))
    m <- match(p$exon_id, u$exon_id)
    message(a, ": rows ", nrow(p), ", not in the unifier table ", sum(is.na(m)))
    stopifnot(!anyNA(m))
    new <- u[m, c("exon_id", samples), with = FALSE]
    setnames(new, 1, strsplit(hdr[3], "\t", fixed = TRUE)[[1]][1])

    f_new <- file.path(dir_rel, basename(f_pub))
    con <- gzfile(f_new, "w")
    writeLines(hdr[1:2], con)
    close(con)
    fwrite(new, f_new, sep = "\t", quote = FALSE, append = TRUE, col.names = TRUE, compress = "gzip")
    ## Read it back, to check what was written
    back <- fread(f_new, skip = 2, colClasses = "character", sep = "\t")
    stopifnot(identical(readLines(gzfile(f_new), n = 3), hdr), identical(unname(as.list(back)), unname(as.list(new))))

    rbindlist(lapply(samples, function(s) {
        data.table(
            project = project, annotation = a, run = s, status = cols[run == s, status],
            rows = nrow(p), rows_changed = sum(p[[s]] != new[[s]])
        )
    }))
}))
fwrite(res, file.path(dir_out, "comparisons", paste0(project, ".tsv")), sep = "\t")
print(res, nrows = 200)
message("Not affected but changed: ", res[status != "differ" & rows_changed > 0, .N],
    "; affected and unchanged: ", res[status == "differ" & rows_changed == 0, .N])

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
