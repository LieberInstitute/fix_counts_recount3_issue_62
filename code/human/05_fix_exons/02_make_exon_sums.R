## Phase 2 of human_plan.md: write the exon sums of the 6 annotations of a
## tranche 4 project with each sample's own column of the 2020 unifier table
## (01_split_rejoined4.sh), in the layout of the published files
## (00_download_published.sh): the same 2 "##" lines, the same rows (exon ids,
## repeated ones included) in the same order, and the same sample columns in
## the same order. The values are copied as text, so they keep the published
## number format.
##
## Rows with the same exon id always have the same values in the published
## files (human_plan.md), so each row gets the values of its exon id.
##
## To fit large projects in memory, samples are processed 200 at a time: each
## group's new values are compared with the published ones and written to a
## temporary file, and the groups are then pasted together.
##
## Writes, under processed-data/human/05_fix_exons/02_make_exon_sums/:
## * release/human/data_sources/sra/exon_sums/<lo>/<project>/sra.exon_sums.<project>.<annotation>.gz
##   (not in git)
## * comparisons/<project>.tsv: for each annotation and sample, the rows, the
##   rows whose value changed, and whether the sample was affected (status
##   "differ" in 04_match_candidates/columns.tsv.gz).
##
## Usage: Rscript 02_make_exon_sums.R SRP150244

library("here")
library("data.table")
library("sessioninfo")

project <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(project))
annotations <- c("G026", "G029", "F006", "R109", "ERCC", "SIRV")
## GROUP_SIZE can be set to test the grouping on small projects
group_size <- as.integer(Sys.getenv("GROUP_SIZE", "200"))
lo <- substr(project, nchar(project) - 1, nchar(project))
dir_pub <- here("processed-data", "human", "05_fix_exons", "published", lo, project)
dir_out <- here("processed-data", "human", "05_fix_exons", "02_make_exon_sums")
dir_rel <- file.path(dir_out, "release", "human", "data_sources", "sra", "exon_sums", lo, project)
dir.create(dir_rel, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_out, "comparisons"), showWarnings = FALSE)
dir_tmp <- tempfile(paste0(project, "_"), tmpdir = dir_out)
dir.create(dir_tmp)

cols <- fread(here("processed-data", "human", "05_fix_exons", "04_match_candidates", "columns.tsv.gz"))[project == get("project", envir = globalenv())]
f_u <- here("processed-data", "human", "05_fix_exons", "01_split_rejoined4", paste0(project, ".tsv.gz"))
u_head <- names(fread(f_u, nrows = 0, sep = "\t"))
stopifnot(setequal(u_head[-1], cols$run))
u_ids <- fread(f_u, select = 1L, colClasses = "character", sep = "\t")[[1]]
stopifnot(!anyDuplicated(u_ids))
message(Sys.time(), " ", project, ": unifier rows ", length(u_ids), ", samples ", length(u_head) - 1, " (affected ", sum(cols$status == "differ"), ")")

res <- rbindlist(lapply(annotations, function(a) {
    f_pub <- file.path(dir_pub, paste0("sra.exon_sums.", project, ".", a, ".gz"))
    stopifnot(file.exists(f_pub))
    hdr <- readLines(gzfile(f_pub), n = 3)
    stopifnot(startsWith(hdr[1:2], "##"), startsWith(hdr[3], "chromosome|start_1base|end_1base|strand"))
    head3 <- strsplit(hdr[3], "\t", fixed = TRUE)[[1]]
    samples <- head3[-1]
    stopifnot(setequal(samples, cols$run), !anyDuplicated(samples))
    p_ids <- fread(f_pub, skip = 2, select = 1L, colClasses = "character", sep = "\t")[[1]]
    m <- match(p_ids, u_ids)
    message(Sys.time(), " ", a, ": rows ", length(p_ids), ", not in the unifier table ", sum(is.na(m)))
    stopifnot(!anyNA(m))

    groups <- split(samples, ceiling(seq_along(samples) / group_size))
    f_ids <- file.path(dir_tmp, "ids.tsv")
    fwrite(data.table(p_ids), f_ids, col.names = FALSE, quote = FALSE)
    out <- list()
    for (g in seq_along(groups)) {
        s <- groups[[g]]
        u <- fread(f_u, select = s, colClasses = "character", sep = "\t")
        new <- u[m]
        rm(u)
        p <- fread(f_pub, skip = 2, select = s, colClasses = "character", sep = "\t")
        stopifnot(nrow(p) == length(p_ids))
        out[[g]] <- data.table(
            project = project, annotation = a, run = s, status = cols[match(s, run), status],
            rows = length(p_ids), rows_changed = vapply(s, function(x) sum(p[[x]] != new[[x]]), integer(1))
        )
        rm(p)
        fwrite(new[, s, with = FALSE], file.path(dir_tmp, sprintf("group_%04d.tsv", g)), sep = "\t", quote = FALSE, col.names = FALSE)
        rm(new)
        gc(verbose = FALSE)
    }

    f_new <- file.path(dir_rel, basename(f_pub))
    f_part <- paste0(f_new, ".part")
    con <- gzfile(f_part, "w")
    writeLines(hdr, con)
    close(con)
    st <- system2("bash", c("-c", shQuote(paste0(
        "set -o pipefail; paste ", shQuote(f_ids), " ", paste(shQuote(file.path(dir_tmp, sprintf("group_%04d.tsv", seq_along(groups)))), collapse = " "),
        " | pigz -p 4 >> ", shQuote(f_part)
    ))))
    stopifnot(st == 0)
    unlink(file.path(dir_tmp, c("ids.tsv", sprintf("group_%04d.tsv", seq_along(groups)))))
    ## Check what was written: the header lines, the number of rows and of
    ## fields in every row, and the exon ids
    chk <- system2("bash", c("-c", shQuote(paste0(
        "set -o pipefail; gzip -dc ", shQuote(f_part), " | awk -F'\\t' -v nf=", length(head3),
        " 'NR > 3 && NF != nf { bad++ } END { print NR - 3, bad + 0 }'"
    ))), stdout = TRUE)
    chk <- as.integer(strsplit(chk, " ")[[1]])
    stopifnot(identical(readLines(gzfile(f_part), n = 3), hdr), chk[1] == length(p_ids), chk[2] == 0)
    stopifnot(identical(fread(f_part, skip = 2, select = 1L, colClasses = "character", sep = "\t")[[1]], p_ids))
    file.rename(f_part, f_new)
    rbindlist(out)
}))
fwrite(res, file.path(dir_out, "comparisons", paste0(project, ".tsv")), sep = "\t")
unlink(dir_tmp, recursive = TRUE)
message(Sys.time(), " Not affected but changed: ", res[status != "differ" & rows_changed > 0, .N],
    "; affected and unchanged: ", res[status == "differ" & rows_changed == 0, .N],
    " (", paste(res[status == "differ" & rows_changed == 0, unique(annotation)], collapse = ", "), ")")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
