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
dir_unify <- here("processed-data", "mouse", "02_unify", "01_unify", lo, project)
dir_sync <- here("processed-data", "mouse", "03_sync", "01_sync_to_recount3")
dir_release <- file.path(dir_sync, "release")
dir_complete <- file.path(dir_sync, "complete")
dir_out <- file.path(dir_sync, "comparisons", lo, project)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(file.path(dir_unify, "01_unify_done.txt")))

## Samples in the recount3 metadata, in the metadata order
samples_md <- fread(file.path(dir_unify, "samples_recount3.tsv"), header = FALSE)[[2]]

recount3_url <- "http://duffel.rail.bio/recount3/mouse/data_sources/sra"
## duffel.rail.bio sometimes answers 404 for files that exist (for example
## sra.gene_sums.SRP045223.ERCC.gz on 2026-12-15), so downloads are retried.
## They use curl: download.file() stops after options("timeout") seconds (60
## by default), too little for the 15.9 GB exon sums of SRP150473.
download_retry <- function(url, destfile, tries = 5) {
    for (i in seq_len(tries)) {
        ok <- system2("curl", c("-sSfL", "--retry", "3", "-o", shQuote(destfile), shQuote(url))) == 0
        if (ok) return(invisible(destfile))
        message(Sys.time(), " Download failed (try ", i, " of ", tries, "): ", url)
        Sys.sleep(30 * i)
    }
    stop("Could not download ", url)
}
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
setDTthreads(n_threads)

## The sums files of large projects do not fit in memory (the exon sums of
## SRP150473 have 841,916 rows and 28,650 samples), so the published and new
## files are read in blocks of rows, streaming from pigz. The rows of the new
## exon sums files are in a slightly different order than in the published
## files (each row is at most a few hundred rows away), so the new rows are
## kept in a buffer until no later block needs them.

## Rows per block, so that a block has at most about 5e7 counts (the
## SYNC_BLOCK_VALUES environment variable changes it, for testing)
block_values <- as.numeric(Sys.getenv("SYNC_BLOCK_VALUES", "5e7"))
block_size <- function(n_samples) max(1L, as.integer(block_values %/% max(1L, n_samples)))

## Open a sums file: read its leading "##" lines and its header line, and
## leave the connection at the first row of counts
open_sums <- function(path) {
    con <- pipe(paste("pigz -dc", shQuote(path)), "r")
    meta <- character(0)
    repeat {
        line <- readLines(con, n = 1)
        stopifnot("No header line" = length(line) == 1)
        if (!startsWith(line, "##")) break
        meta <- c(meta, line)
    }
    list(con = con, meta = meta, header = strsplit(line, "\t", fixed = TRUE)[[1]])
}

## Read the leading "##" lines and the header line of a sums file
read_header <- function(path) {
    con <- gzfile(path, "r")
    on.exit(close(con))
    meta <- character(0)
    repeat {
        line <- readLines(con, n = 1)
        stopifnot("No header line" = length(line) == 1)
        if (!startsWith(line, "##")) break
        meta <- c(meta, line)
    }
    list(meta = meta, header = strsplit(line, "\t", fixed = TRUE)[[1]])
}

## Read the next n rows of counts (NULL at the end of the file)
read_rows <- function(sums, n) {
    lines <- readLines(sums$con, n = n)
    if (length(lines) == 0) return(NULL)
    fread(
        text = lines,
        sep = "\t",
        header = FALSE,
        col.names = sums$header,
        colClasses = c("character", rep("integer64", length(sums$header) - 1)),
        nThread = n_threads
    )
}

## The row ids (first column) of a sums file, without the header line
read_ids <- function(path) {
    fread(
        cmd = paste("pigz -dc", shQuote(path), "| grep -v '^##' | cut -f1"),
        sep = "\t",
        header = TRUE,
        colClasses = "character",
        nThread = n_threads
    )[[1]]
}

## The row of a sums file for one row id
read_row <- function(path, header, id) {
    fread(
        cmd = paste0("pigz -dc ", shQuote(path), " | grep -m 1 -F ", shQuote(paste0(id, "\t"))),
        sep = "\t",
        header = FALSE,
        col.names = header,
        colClasses = c("character", rep("integer64", length(header) - 1))
    )
}

## Go through the published (old) and new files block by block. For each
## block of rows of the published file, block_fun() gets the published rows
## and the matching new rows, with the columns id + samples in that order.
## Rows of the new file whose id appears more than once are checked against
## the first row with that id: they have to be identical, so that matching
## by id is unambiguous. qser1 (or NULL) gives the row of Qser1 and the
## counts of BX908741.1 to give it (see below).
stream_sums <- function(old_path, new_path, id_old, id_new, samples, block_fun, qser1 = NULL) {
    n_rows <- length(id_old)
    n_block <- block_size(length(samples))
    ## Row of the new file for each row of the published file, first row of
    ## the new file with each id, and the smallest of each from a row onward,
    ## to know which new rows can leave the buffer
    m <- match(id_old, id_new)
    f <- match(id_new, id_new)
    need_m <- rev(cummin(rev(m)))
    need_f <- rev(cummin(rev(f)))

    old <- open_sums(old_path)
    new <- open_sums(new_path)
    on.exit({
        close(old$con)
        close(new$con)
    })
    cols <- c(new$header[1], samples)

    buf <- NULL
    buf_start <- 1L ## new row number of the first row in buf
    buf_end <- 0L ## new row number of the last row in buf
    read_new <- function() {
        chunk <- read_rows(new, n_block)
        if (is.null(chunk)) return(FALSE)
        rows <- buf_end + seq_len(nrow(chunk))
        stopifnot("Row ids of the new file changed while reading" = identical(chunk[[1]], id_new[rows]))
        buf <<- if (is.null(buf)) chunk else rbind(buf, chunk)
        buf_end <<- buf_end + nrow(chunk)
        dup <- rows[f[rows] != rows]
        if (length(dup) > 0) {
            stopifnot("First row of a duplicated id left the buffer" = all(f[dup] >= buf_start))
            i_dup <- dup - buf_start + 1L
            i_first <- f[dup] - buf_start + 1L
            for (j in seq_along(buf)[-1]) {
                if (any(buf[[j]][i_dup] != buf[[j]][i_first])) {
                    stop("Duplicated row ids have different counts in the new file")
                }
            }
        }
        TRUE
    }

    e <- 0L
    repeat {
        old_block <- read_rows(old, n_block)
        if (is.null(old_block)) break
        s <- e + 1L
        e <- e + nrow(old_block)
        stopifnot("Row ids of the published file changed while reading" = identical(old_block[[1]], id_old[s:e]))
        while (buf_end < max(m[s:e])) {
            stopifnot("The new file ended early" = read_new())
        }
        new_block <- buf[m[s:e] - buf_start + 1L, cols, with = FALSE]
        stopifnot(identical(new_block[[1]], id_old[s:e]))
        if (!is.null(qser1) && qser1$row >= s && qser1$row <= e) {
            for (sample in samples) {
                set(new_block, i = qser1$row - s + 1L, j = sample, value = qser1$bx[[sample]])
            }
        }
        block_fun(old_block, new_block, s, e)
        rm(old_block, new_block)

        ## Drop the new rows that no later block needs
        if (e < n_rows) {
            keep_from <- min(need_m[e + 1L], if (buf_end < length(id_new)) need_f[buf_end + 1L] else Inf)
            if (keep_from > buf_start) {
                keep <- seq.int(keep_from - buf_start + 1L, length.out = max(0L, buf_end - keep_from + 1L))
                buf <- buf[keep]
                buf_start <- as.integer(keep_from)
            }
        }
    }
    ## Read the rest of the new file to check its duplicated rows
    while (read_new()) NULL
    stopifnot(
        "The published file has fewer rows than its ids" = e == n_rows,
        "The new file has fewer rows than its ids" = buf_end == length(id_new)
    )
    invisible(NULL)
}

sync_one <- function(type, annotation) {
    file_name <- paste0("sra.", type, "_sums.", project, ".", annotation, ".gz")
    message(Sys.time(), " Syncing ", file_name)

    ## Published recount3 file
    old_file <- file.path(tempdir(), file_name)
    on.exit(unlink(old_file), add = TRUE)
    download_retry(
        paste(recount3_url, paste0(type, "_sums"), lo, project, file_name, sep = "/"),
        old_file
    )
    old <- read_header(old_file)

    ## New file from the unifier
    new_file <- file.path(dir_unify, paste0(type, "_sums"), file_name)
    new <- read_header(new_file)

    ## Check that both files have the same rows and samples
    id_old <- read_ids(old_file)
    id_new <- read_ids(new_file)
    stopifnot(
        "Row id column names differ" = old$header[1] == new$header[1],
        "Different numbers of rows" = length(id_old) == length(id_new)
    )
    ## Exons shared by several genes appear more than once in the exon sums
    ## files, with the same id (coordinates and strand). Each id has to appear
    ## the same number of times in both files. stream_sums() checks that the
    ## duplicated rows of the new file are identical.
    n_old <- data.table(id = id_old)[, .(n_old = .N), by = id]
    n_new <- data.table(id = id_new)[, .(n_new = .N), by = id]
    n_both <- merge(n_old, n_new, by = "id", all = TRUE)
    stopifnot("Row ids differ" = with(n_both, !anyNA(n_old) && !anyNA(n_new) && all(n_old == n_new)))
    n_dup <- n_both[n_new > 1, .N]
    if (n_dup > 0) message(Sys.time(), " ", n_dup, " row ids appear more than once")

    samples_old <- old$header[-1]
    samples_new <- new$header[-1]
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
    in_published <- samples %in% samples_old
    s_pub <- samples[in_published]

    ## Reproduce the gene counts of the unifier used for the original recount3
    ## release (2020) for Qser1. Qser1 (ENSMUSG00000074994.5) and BX908741.1
    ## (ENSMUSG00000118575.1) have the same coordinates and strand, and are the
    ## only such pair of M023 genes. BX908741.1 has one more disjoint exon
    ## segment (chr2:104794503-104794657) than Qser1. The 2020 unifier gave
    ## Qser1 the counts of BX908741.1 (they are identical in all published
    ## files that we checked), while unifier 1.1.1 only adds up the segments of
    ## Qser1. We keep the 2020 behavior so that the counts of all recount3
    ## mouse projects can be compared. See the README.
    qser1 <- NULL
    if (type == "gene" && annotation == "M023") {
        i_qser1 <- which(id_old == "ENSMUSG00000074994.5")
        stopifnot(length(i_qser1) == 1, sum(id_new == "ENSMUSG00000118575.1") == 1)
        row_qser1 <- read_row(new_file, new$header, "ENSMUSG00000074994.5")
        row_bx <- read_row(new_file, new$header, "ENSMUSG00000118575.1")
        stopifnot(nrow(row_qser1) == 1, nrow(row_bx) == 1)
        n_qser1_changed <- sum(vapply(samples, function(s) row_qser1[[s]] != row_bx[[s]], logical(1)))
        qser1 <- list(row = i_qser1, bx = row_bx)
        message(Sys.time(), " Qser1 set to the counts of BX908741.1 in ", n_qser1_changed, " samples")
        fwrite(
            data.table(project = project, n_samples = length(samples), n_samples_qser1_changed = n_qser1_changed),
            file.path(dir_out, "qser1_rule.tsv"),
            sep = "\t"
        )
    }

    ## Write the new file with the same layout as the published one, block by
    ## block through pigz, to a temporary name next to its final place
    rel_path <- file.path("mouse", "data_sources", "sra", paste0(type, "_sums"), lo, project, file_name)
    out_file <- file.path(dir_release, rel_path)
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    tmp_out <- paste0(out_file, ".tmp")
    on.exit(unlink(tmp_out), add = TRUE)
    out_con <- pipe(paste("pigz -p", n_threads, ">", shQuote(tmp_out)), "wb")
    writeLines(
        c(
            paste0("##annotation=", annotation),
            paste0("##date.generated=", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
        ),
        out_con
    )
    tmp_block <- file.path(tempdir(), paste0(file_name, ".block.tsv"))
    on.exit(unlink(tmp_block), add = TRUE)

    ## Compare against the published counts, sample by sample. Each sample
    ## gets a fingerprint (2 weighted sums), used to tell which published
    ## column (if any) holds the counts that the new run gives to each sample.
    fp_old <- matrix(0, nrow = 2, ncol = length(samples_old), dimnames = list(NULL, samples_old))
    fp_new <- matrix(0, nrow = 2, ncol = length(samples), dimnames = list(NULL, samples))
    n_diff <- setNames(rep(0, length(s_pub)), s_pub)
    first_block <- TRUE
    stream_sums(old_file, new_file, id_old, id_new, samples, qser1 = qser1, block_fun = function(old_block, new_block, s, e) {
        w <- ((s:e) %% 1009) + 1
        for (sample in samples_old) {
            x <- as.numeric(old_block[[sample]])
            fp_old[, sample] <<- fp_old[, sample] + c(sum(x), sum(x * w))
        }
        for (sample in samples) {
            x <- as.numeric(new_block[[sample]])
            fp_new[, sample] <<- fp_new[, sample] + c(sum(x), sum(x * w))
        }
        for (sample in s_pub) {
            n_diff[sample] <<- n_diff[sample] + sum(new_block[[sample]] != old_block[[sample]])
        }
        fwrite(new_block, tmp_block, sep = "\t", col.names = first_block, quote = FALSE, nThread = n_threads)
        writeBin(readBin(tmp_block, "raw", file.size(tmp_block)), out_con)
        first_block <<- FALSE
    })
    close(out_con)
    stopifnot("pigz failed" = system2("pigz", c("-t", shQuote(tmp_out))) == 0)

    fp_old <- setNames(paste(fp_old[1, ], fp_old[2, ], sep = "_"), samples_old)
    fp_new <- setNames(paste(fp_new[1, ], fp_new[2, ], sep = "_"), samples)
    ## The sample whose new counts match what the published file has for this
    ## sample (NA if none match exactly, or if the sample is not published).
    ## We check the sample itself first, since samples with all counts at 0
    ## match each other.
    match_sample <- rep(NA_character_, length(samples))
    match_sample[in_published] <- ifelse(fp_old[s_pub] == fp_new[s_pub], s_pub, samples[match(fp_old[s_pub], fp_new)])
    comparison <- data.table(
        project = project,
        type = type,
        annotation = annotation,
        sample = samples,
        in_published = in_published,
        n_rows = length(id_old),
        n_rows_different = NA_integer_,
        published_counts_match_new_sample = match_sample
    )
    comparison[in_published, n_rows_different := as.integer(n_diff[s_pub])]

    ## Confirm the fingerprint matches exactly: samples matching themselves
    ## have no different rows, and samples matching another sample are
    ## compared again, row by row
    self <- comparison[!is.na(published_counts_match_new_sample) & published_counts_match_new_sample == sample]
    stopifnot("Fingerprint match with different counts" = all(self$n_rows_different == 0))
    other <- comparison[!is.na(published_counts_match_new_sample) & published_counts_match_new_sample != sample]
    if (nrow(other) > 0) {
        message(Sys.time(), " Checking ", nrow(other), " samples whose published counts match another sample")
        stream_sums(old_file, new_file, id_old, id_new, samples, qser1 = qser1, block_fun = function(old_block, new_block, s, e) {
            for (i in seq_len(nrow(other))) {
                stopifnot(all(old_block[[other$sample[i]]] == new_block[[other$published_counts_match_new_sample[i]]]))
            }
        })
    }

    ## Files with the same counts as the published ones are not written to
    ## release/: there is nothing to upload for them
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
        unlink(out_file)
        ## complete/ gets the published file as downloaded
        stopifnot(file.copy(old_file, complete_file, overwrite = TRUE))
        file_info$complete_bytes <- file.size(complete_file)
        file_info$complete_md5 <- unname(tools::md5sum(complete_file))
        stopifnot(file_info$complete_md5 == unname(tools::md5sum(old_file)))
        return(list(comparison = comparison, file_info = file_info))
    }
    stopifnot(file.rename(tmp_out, out_file))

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
