## Make the new gene and exon sums from 02_unify/01_unify match the layout of
## the published recount3 files: same rows (genes or exons) in the same order,
## same samples (columns) in the same order, and the same 2 "##" header lines
## that recount3::read_counts() skips. Then compare the new counts against the
## published ones.
##
## Samples (runs) missing from the published files but present in the
## recount3 metadata, such as SRR8249435 in SRP170963, are added back.
##
## Files whose counts changed are written to release/, which mirrors the
## recount3 release layout (as in https://recount-opendata.s3.amazonaws.com/recount3/release/
## and http://duffel.rail.bio/recount3/), so they can be uploaded with
## "aws s3 sync" or "rsync" from release/. Their md5 sums and the comparisons
## against the published files go to comparisons/<lo>/<project>/, outside of
## release/, so they are not uploaded.
##
## complete/ has the same layout and all 6 files of each project (gene and exon
## sums for M023, ERCC and SIRV): copies of the files in release/, plus
## byte-for-byte copies of the published files whose counts did not change.
## So it has the correct version of every file of the affected projects, and
## the copies of unchanged files have the same md5 sums as on the mirrors.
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
dir_sync <- here("processed-data", "03_sync", "01_sync_to_recount3")
dir_release <- file.path(dir_sync, "release")
dir_complete <- file.path(dir_sync, "complete")
dir_out <- file.path(dir_sync, "comparisons", lo, project)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(file.path(dir_unify, "01_unify_done.txt")))

## Samples in the recount3 metadata, in the metadata order
samples_md <- fread(file.path(dir_unify, "samples_recount3.tsv"), header = FALSE)[[2]]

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
    on.exit(unlink(old_file), add = TRUE)
    old <- read_sums(old_file)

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

    samples_old <- names(old$sums)[-1]
    samples_new <- names(new$sums)[-1]
    stopifnot(
        "Published samples missing from the new file" = all(samples_old %in% samples_new),
        "New samples missing from the recount3 metadata" = all(samples_new %in% samples_md)
    )
    samples_added <- setdiff(samples_new, samples_old)
    ## Keep the published sample order. If it follows the metadata order (as
    ## in SRP170963), samples added back go to their place in that order.
    if (identical(samples_old, samples_md[samples_md %in% samples_old])) {
        samples <- samples_md[samples_md %in% samples_new]
    } else {
        samples <- c(samples_old, samples_md[samples_md %in% samples_added])
    }
    if (length(samples_added) > 0) {
        message(Sys.time(), " Samples added back: ", paste(samples_added, collapse = ", "))
    }

    ## Re-order the rows and columns to match the published file
    synced <- new$sums[row_match, c(names(old$sums)[1], samples), with = FALSE]
    rm(new)

    ## Reproduce the gene counts of the unifier used for the original recount3
    ## release (2020) for Qser1. Qser1 (ENSMUSG00000074994.5) and BX908741.1
    ## (ENSMUSG00000118575.1) have the same coordinates and strand, and are the
    ## only such pair of M023 genes. BX908741.1 has one more disjoint exon
    ## segment (chr2:104794503-104794657) than Qser1. The 2020 unifier gave
    ## Qser1 the counts of BX908741.1 (they are identical in all published
    ## files that we checked), while unifier 1.1.1 only adds up the segments of
    ## Qser1. We keep the 2020 behavior so that the counts of all recount3
    ## mouse projects can be compared. See the README.
    if (type == "gene" && annotation == "M023") {
        i_qser1 <- which(synced[[1]] == "ENSMUSG00000074994.5")
        i_bx <- which(synced[[1]] == "ENSMUSG00000118575.1")
        stopifnot(length(i_qser1) == 1, length(i_bx) == 1)
        n_qser1_changed <- 0L
        for (s in samples) {
            if (synced[[s]][i_qser1] != synced[[s]][i_bx]) {
                n_qser1_changed <- n_qser1_changed + 1L
                set(synced, i = i_qser1, j = s, value = synced[[s]][i_bx])
            }
        }
        message(Sys.time(), " Qser1 set to the counts of BX908741.1 in ", n_qser1_changed, " samples")
        fwrite(
            data.table(project = project, n_samples = length(samples), n_samples_qser1_changed = n_qser1_changed),
            file.path(dir_out, "qser1_rule.tsv"),
            sep = "\t"
        )
    }

    ## Compare against the published counts, sample by sample
    fp_old <- vapply(samples_old, function(s) fingerprint(old$sums[[s]]), character(1))
    fp_new <- vapply(samples, function(s) fingerprint(synced[[s]]), character(1))
    in_published <- samples %in% samples_old
    n_rows_different <- rep(NA_integer_, length(samples))
    n_rows_different[in_published] <- vapply(samples[in_published], function(s) {
        sum(synced[[s]] != old$sums[[s]])
    }, integer(1))
    ## The sample whose new counts match what the published file has for this
    ## sample (NA if none match exactly, or if the sample is not published).
    ## We check the sample itself first, since samples with all counts at 0
    ## match each other.
    match_sample <- rep(NA_character_, length(samples))
    s_pub <- samples[in_published]
    match_sample[in_published] <- ifelse(fp_old[s_pub] == fp_new[s_pub], s_pub, samples[match(fp_old[s_pub], fp_new)])
    comparison <- data.table(
        project = project,
        type = type,
        annotation = annotation,
        sample = samples,
        in_published = in_published,
        n_rows = length(id_old),
        n_rows_different = n_rows_different,
        published_counts_match_new_sample = match_sample
    )
    ## Confirm the fingerprint matches exactly
    matched <- comparison[!is.na(published_counts_match_new_sample)]
    for (i in seq_len(nrow(matched))) {
        stopifnot(all(old$sums[[matched$sample[i]]] == synced[[matched$published_counts_match_new_sample[i]]]))
    }
    rm(old)

    ## Files with the same counts as the published ones are not written: there
    ## is nothing to upload for them
    rel_path <- file.path("mouse", "data_sources", "sra", paste0(type, "_sums"), lo, project, file_name)
    changed <- length(samples_added) > 0 || any(comparison$n_rows_different > 0, na.rm = TRUE)
    file_info <- data.table(
        project = project,
        type = type,
        annotation = annotation,
        file = rel_path,
        written = changed,
        n_samples = length(samples),
        n_samples_added = length(samples_added),
        n_samples_changed = sum(comparison$n_rows_different > 0, na.rm = TRUE),
        bytes = NA_real_,
        md5 = NA_character_,
        complete_source = ifelse(changed, "new", "published"),
        complete_bytes = NA_real_,
        complete_md5 = NA_character_
    )
    complete_file <- file.path(dir_complete, rel_path)
    dir.create(dirname(complete_file), showWarnings = FALSE, recursive = TRUE)
    if (!changed) {
        message(Sys.time(), " Same counts as the published file: not written to release/")
        ## Remove a copy written by an earlier run of this script, so that
        ## release/ only has files that differ from the published ones
        unlink(file.path(dir_release, rel_path))
        ## complete/ gets the published file as downloaded
        stopifnot(file.copy(old_file, complete_file, overwrite = TRUE))
        file_info$complete_bytes <- file.size(complete_file)
        file_info$complete_md5 <- unname(tools::md5sum(complete_file))
        stopifnot(file_info$complete_md5 == unname(tools::md5sum(old_file)))
        return(list(comparison = comparison, file_info = file_info))
    }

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
    out_file <- file.path(dir_release, rel_path)
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    stopifnot(system2("pigz", c("-f", "-p", n_threads, "-c", shQuote(tmp_file)), stdout = out_file) == 0)
    unlink(tmp_file)

    ## Check that recount3 reads the new file like the published one, with all
    ## the samples in the header and the added samples readable
    con <- gzfile(out_file, "r")
    header <- strsplit(readLines(con, n = 3)[3], "\t")[[1]]
    close(con)
    stopifnot(identical(header[-1], samples))
    check <- recount3:::read_counts(out_file, samples = unique(c(samples[seq_len(min(3, length(samples)))], samples_added)))
    stopifnot(identical(rownames(check), id_old))

    file_info$bytes <- file.size(out_file)
    file_info$md5 <- unname(tools::md5sum(out_file))

    ## complete/ gets a copy of the new file
    stopifnot(file.copy(out_file, complete_file, overwrite = TRUE))
    file_info$complete_bytes <- file.size(complete_file)
    file_info$complete_md5 <- unname(tools::md5sum(complete_file))
    stopifnot(file_info$complete_md5 == file_info$md5)
    list(comparison = comparison, file_info = file_info)
}

results <- unlist(lapply(
    c("gene", "exon"),
    function(type) lapply(c("M023", "ERCC", "SIRV"), function(annotation) sync_one(type, annotation))
), recursive = FALSE)
comparisons <- rbindlist(lapply(results, "[[", "comparison"))
release_files <- rbindlist(lapply(results, "[[", "file_info"))
fwrite(comparisons, file.path(dir_out, "comparison_with_published.tsv"), sep = "\t")
## Files to upload: path relative to release/ (and complete/), size and md5
## sum, plus the source, size and md5 sum of the copy in complete/
print(release_files)
fwrite(release_files, file.path(dir_out, "release_files.tsv"), sep = "\t")

## Summary of the differences against the published files
summary_dt <- comparisons[, .(
    n_samples = .N,
    n_samples_added = sum(!in_published),
    ## recount3::create_rse() needs every metadata sample in the sums files
    all_metadata_samples_present = all(samples_md %in% sample),
    n_samples_changed = sum(n_rows_different > 0, na.rm = TRUE),
    n_samples_published_matches_other_sample = sum(!is.na(published_counts_match_new_sample) & published_counts_match_new_sample != sample),
    n_samples_published_matches_no_sample = sum(in_published & is.na(published_counts_match_new_sample))
), by = .(project, type, annotation)]
print(summary_dt)
fwrite(summary_dt, file.path(dir_out, "comparison_summary.tsv"), sep = "\t")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
