## Make the new gene and exon sums from 02_unify/01_unify match the layout of
## the published recount3 files: same rows (genes or exons) in the same order,
## same samples (columns) in the same order, and the same 2 "##" header lines
## that recount3::read_counts() skips. Then compare the new counts against the
## published ones.
##
## Usage: Rscript 01_sync_to_recount3.R SRP170963

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and writing large tables fast
library("bit64") ## gene sums can be larger than the R integer limit
library("sessioninfo") ## for reproducibility information

project <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(project), grepl("^[A-Z]RP[0-9]+$", project))
lo <- substr(project, nchar(project) - 1, nchar(project))
message(Sys.time(), " Project: ", project)

## Define & create the output directory
dir_unify <- here("processed-data", "02_unify", "01_unify", lo, project)
dir_out <- here("processed-data", "03_sync", "01_sync_to_recount3", lo, project)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(file.path(dir_unify, "01_unify_done.txt")))

recount3_url <- "http://duffel.rail.bio/recount3/mouse/data_sources/sra"
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
setDTthreads(n_threads)

## Read a recount3 sums file: the leading "##" lines, then a table whose first
## column is the gene or exon id and the rest are samples
read_sums <- function(path) {
    con <- gzfile(path, "r")
    top <- readLines(con, n = 10)
    close(con)
    n_meta <- which(!startsWith(top, "##"))[1] - 1
    sums <- fread(
        cmd = paste("pigz -dc", shQuote(path)),
        skip = n_meta,
        sep = "\t",
        header = TRUE,
        integer64 = "integer64",
        nThread = n_threads
    )
    list(meta = top[seq_len(n_meta)], sums = sums)
}

## A fingerprint for each sample column, used to tell which published column
## (if any) holds the counts that the new run gives to each sample
fingerprint <- function(x) {
    x <- as.numeric(x)
    w <- (seq_along(x) %% 1009) + 1
    paste(sum(x), sum(x * w), sep = "_")
}

sync_one <- function(type, annotation) {
    file_name <- paste0("sra.", type, "_sums.", project, ".", annotation, ".gz")
    message(Sys.time(), " Syncing ", file_name)

    ## Published recount3 file
    old_file <- file.path(tempdir(), file_name)
    download.file(
        paste(recount3_url, paste0(type, "_sums"), lo, project, file_name, sep = "/"),
        old_file,
        mode = "wb",
        quiet = TRUE
    )
    old <- read_sums(old_file)
    unlink(old_file)

    ## New file from the unifier
    new <- read_sums(file.path(dir_unify, paste0(type, "_sums"), file_name))

    ## Check that both files have the same rows and samples
    id_old <- old$sums[[1]]
    id_new <- new$sums[[1]]
    stopifnot(
        "Row id column names differ" = names(old$sums)[1] == names(new$sums)[1],
        "Different numbers of rows" = length(id_old) == length(id_new)
    )
    ## Exons shared by several genes appear more than once in the exon sums
    ## files, with the same id (coordinates and strand). Each id has to appear
    ## the same number of times in both files, and the duplicated rows of the
    ## new file have to be identical, so that matching by id is unambiguous.
    n_old <- data.table(id = id_old)[, .(n_old = .N), by = id]
    n_new <- data.table(id = id_new)[, .(n_new = .N), by = id]
    n_both <- merge(n_old, n_new, by = "id", all = TRUE)
    stopifnot("Row ids differ" = with(n_both, !anyNA(n_old) && !anyNA(n_new) && all(n_old == n_new)))
    dup_ids <- n_both[n_new > 1, id]
    if (length(dup_ids) > 0) {
        dups <- new$sums[id_new %in% dup_ids]
        stopifnot("Duplicated row ids have different counts in the new file" = uniqueN(dups) == length(dup_ids))
        message(Sys.time(), " ", length(dup_ids), " row ids appear more than once, with identical counts")
    }
    row_match <- match(id_old, id_new)

    samples <- names(old$sums)[-1]
    stopifnot(
        "Different numbers of samples" = length(samples) == ncol(new$sums) - 1,
        "Sample names differ" = all(samples %in% names(new$sums)[-1])
    )

    ## Re-order the rows and columns to match the published file
    synced <- new$sums[row_match, c(names(old$sums)[1], samples), with = FALSE]
    rm(new)

    ## Compare against the published counts, sample by sample
    fp_old <- vapply(samples, function(s) fingerprint(old$sums[[s]]), character(1))
    fp_new <- vapply(samples, function(s) fingerprint(synced[[s]]), character(1))
    comparison <- data.table(
        project = project,
        type = type,
        annotation = annotation,
        sample = samples,
        n_rows = length(id_old),
        n_rows_different = vapply(samples, function(s) {
            sum(synced[[s]] != old$sums[[s]])
        }, integer(1)),
        ## The sample whose new counts match what the published file has for
        ## this sample (NA if none match exactly). We check the sample itself
        ## first, since samples with all counts at 0 match each other.
        published_counts_match_new_sample = ifelse(fp_old == fp_new, samples, samples[match(fp_old, fp_new)])
    )
    ## Confirm the fingerprint matches exactly
    matched <- comparison[!is.na(published_counts_match_new_sample)]
    for (i in seq_len(nrow(matched))) {
        stopifnot(all(old$sums[[matched$sample[i]]] == synced[[matched$published_counts_match_new_sample[i]]]))
    }
    rm(old)

    ## Write the new file with the same layout as the published one
    tmp_file <- file.path(tempdir(), sub("\\.gz$", "", file_name))
    writeLines(
        c(
            paste0("##annotation=", annotation),
            paste0("##date.generated=", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
        ),
        tmp_file
    )
    fwrite(synced, tmp_file, sep = "\t", append = TRUE, col.names = TRUE, quote = FALSE, nThread = n_threads)
    out_file <- file.path(dir_out, file_name)
    stopifnot(system2("pigz", c("-f", "-p", n_threads, "-c", shQuote(tmp_file)), stdout = out_file) == 0)
    unlink(tmp_file)

    ## Check that recount3 reads the new file like the published one
    check <- recount3:::read_counts(out_file, samples = samples[seq_len(min(3, length(samples)))])
    stopifnot(identical(rownames(check), id_old))

    comparison
}

comparisons <- rbindlist(lapply(
    c("gene", "exon"),
    function(type) rbindlist(lapply(c("M023", "ERCC", "SIRV"), function(annotation) sync_one(type, annotation)))
))
fwrite(comparisons, file.path(dir_out, "comparison_with_published.tsv"), sep = "\t")

## Summary of the differences against the published files
summary_dt <- comparisons[, .(
    n_samples = .N,
    n_samples_changed = sum(n_rows_different > 0),
    n_samples_published_matches_other_sample = sum(!is.na(published_counts_match_new_sample) & published_counts_match_new_sample != sample),
    n_samples_published_matches_no_sample = sum(is.na(published_counts_match_new_sample))
), by = .(project, type, annotation)]
print(summary_dt)
fwrite(summary_dt, file.path(dir_out, "comparison_summary.tsv"), sep = "\t")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
