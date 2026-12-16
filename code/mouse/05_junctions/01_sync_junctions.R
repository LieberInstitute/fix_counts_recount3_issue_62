## Make the junction files from 02_unify/01_unify.sh with WITH_JUNCTIONS=1
## (processed-data/mouse/05_junctions/01_unify_junctions) match the published
## recount3 junction files of a project, and add the samples missing from
## them.
##
## recount3 has 3 junction files per mouse project (it does not publish the
## UNIQUE files that the unifier also makes):
## * sra.junctions.<project>.ALL.ID.gz: the rail_id of each column
## * sra.junctions.<project>.ALL.RR.gz: one row per junction (coordinates,
##   motifs and annotation)
## * sra.junctions.<project>.ALL.MM.gz: the counts, as a sparse matrix in
##   Matrix Market format (rows of RR by columns of ID)
##
## The unifier assigns its own rail_ids (ids.tsv), so the new columns get the
## recount3 rail_ids of their samples, from the recount3 metadata, and are
## sorted by rail_id like the published files. The new RR file is used as
## is: every published junction has to be in it, in the same order, with
## the same text, and the junctions of the added samples are new rows. Every
## count of the published samples has to be the same as in the published
## files. Each added sample has to have as many junctions as its STAR file
## (from 04_explore/02_junction_samples.sh).
##
## Samples that 01_unify.sh left out cannot be added; they are listed in
## comparisons/<lo>/<project>/junctions_expected_samples.tsv. If no sample is
## added and no count is repaired, nothing is written.
##
## The 3 files go to release/ and complete/ in
## processed-data/mouse/03_sync/01_sync_to_recount3, next to the gene and exon
## sums, and their md5 sums to comparisons/<lo>/<project>/release_files_junctions.tsv.
##
## The only published counts allowed to change are those of the STAR
## junction lines that 01_unify.sh repaired (repaired_sjout.tsv; so far only
## one line of SRR6378535 in SRP126833, published with a count of 133294088
## instead of 27), listed in junctions_repaired_counts.tsv, and those of
## "replaced" samples: published samples that 01_unify.sh (REALIGNED=1) took
## from runs realigned by 06_realign/04_realign_runs.sh, because their 2020
## STAR file was cut off (06_realign/08_list_cut_sjout.sh), so their
## published junction counts are incomplete. For each replaced sample, every
## published count has to be in the new files, all but at most one (the
## junction of the glued last line of the 2020 STAR file) with the same
## value, and the sample has as many junctions as its realigned STAR file.
## They are listed in junctions_replaced_samples.tsv.
##
## Usage: Rscript 01_sync_junctions.R SRP170963

library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and writing large tables fast
library("Matrix") ## to check that the new MM files can be read
library("sessioninfo") ## for reproducibility information

project <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(project), grepl("^[A-Z]RP[0-9]+$", project))
lo <- substr(project, nchar(project) - 1, nchar(project))
message(Sys.time(), " Project: ", project)

dir_new <- here("processed-data", "mouse", "05_junctions", "01_unify_junctions", lo, project)
stopifnot(file.exists(file.path(dir_new, "01_unify_done.txt")))
dir_sync <- here("processed-data", "mouse", "03_sync", "01_sync_to_recount3")
dir_out <- file.path(dir_sync, "comparisons", lo, project)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
setDTthreads(n_threads)
recount3_url <- "http://duffel.rail.bio/recount3/mouse/data_sources/sra"
file_base <- paste0("sra.junctions.", project, ".ALL.")
rel_dir <- file.path("mouse", "data_sources", "sra", "junctions", lo, project)

## Published files
## duffel.rail.bio sometimes answers 404 for files that exist, so downloads
## are retried
download <- function(url, tries = 5) {
    f <- file.path(tempdir(), basename(url))
    for (i in seq_len(tries)) {
        ok <- tryCatch(download.file(url, f, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE, warning = function(w) FALSE)
        if (ok) return(f)
        message(Sys.time(), " Download failed (try ", i, " of ", tries, "): ", url)
        Sys.sleep(30 * i)
    }
    stop("Could not download ", url)
}
pub <- vapply(c("ID", "RR", "MM"), function(x) download(paste(recount3_url, "junctions", lo, project, paste0(file_base, x, ".gz"), sep = "/")), character(1))
new <- vapply(c("ID", "RR", "MM"), function(x) file.path(dir_new, "junctions", paste0(file_base, x, ".gz")), character(1))
stopifnot(all(file.exists(new)))

## Samples: published columns, by recount3 rail_id
md <- fread(download(paste(recount3_url, "metadata", lo, project, paste0("sra.recount_project.", project, ".MD.gz"), sep = "/")))
stopifnot(!anyDuplicated(md$rail_id), !anyDuplicated(md$external_id))
id_pub <- fread(pub[["ID"]])$rail_id
s_pub <- md$external_id[match(id_pub, md$rail_id)]
## New columns, by the unifier's rail_ids
ids_unifier <- fread(file.path(dir_new, "junctions", "ids.tsv"), header = FALSE, col.names = c("study", "sample", "rail_id"))
id_new_unifier <- fread(new[["ID"]])$rail_id
s_new <- ids_unifier$sample[match(id_new_unifier, ids_unifier$rail_id)]
stopifnot(
    "Published rail_ids missing from the metadata" = !anyNA(s_pub),
    "New rail_ids missing from ids.tsv" = !anyNA(s_new),
    "New samples missing from the metadata" = all(s_new %in% md$external_id),
    "Published samples missing from the new files" = all(s_pub %in% s_new),
    !anyDuplicated(s_pub), !anyDuplicated(s_new)
)
samples_added <- setdiff(s_new, s_pub)
message(Sys.time(), " Samples added: ", paste(samples_added, collapse = ", "))
## Columns of the output, sorted by recount3 rail_id
id_new <- md$rail_id[match(s_new, md$external_id)]
col_out <- order(id_new) ## new column index of each output column
col_of_new <- match(seq_along(id_new), col_out) ## output column of each new column

## Junctions: the RR files as text lines
read_lines_gz <- function(f) {
    con <- gzfile(f, "r")
    on.exit(close(con))
    readLines(con)
}
rr_pub <- read_lines_gz(pub[["RR"]])
rr_new <- read_lines_gz(new[["RR"]])
stopifnot("RR headers differ" = identical(rr_pub[1], rr_new[1]))
rr_pub <- rr_pub[-1]
rr_new <- rr_new[-1]
## Key: chromosome, start, end and strand (columns 1, 2, 3 and 5)
rr_key <- function(lines) {
    x <- tstrsplit(lines, "\t", fixed = TRUE, keep = c(1, 2, 3, 5))
    paste(x[[1]], x[[2]], x[[3]], x[[4]], sep = ":")
}
k_pub <- rr_key(rr_pub)
k_new <- rr_key(rr_new)
row_of_pub <- match(k_pub, k_new) ## new row of each published row
stopifnot(
    "Duplicated junctions" = !anyDuplicated(k_pub) && !anyDuplicated(k_new),
    "Published junctions missing from the new RR file" = !anyNA(row_of_pub),
    "Published junctions in a different order" = !is.unsorted(row_of_pub, strictly = TRUE),
    "Published junctions with different RR lines" = identical(rr_pub, rr_new[row_of_pub])
)
message(Sys.time(), " ", length(k_pub), " published junctions, ", length(k_new) - length(k_pub), " new ones")

## Counts: the MM files as (row, column, count) entries
read_mm <- function(f) {
    con <- gzfile(f, "r")
    top <- readLines(con, n = 3)
    close(con)
    dims <- as.numeric(strsplit(trimws(top[3]), "[[:space:]]+")[[1]])
    mm <- fread(cmd = paste("pigz -dc", shQuote(f)), skip = 3, header = FALSE, col.names = c("i", "j", "x"), nThread = n_threads)
    stopifnot(nrow(mm) == dims[3])
    list(top = top, dims = dims, mm = mm)
}
mm_pub <- read_mm(pub[["MM"]])
mm_new <- read_mm(new[["MM"]])
stopifnot(
    ## The second line is a comment of dashes, whose length varies (40 or 41)
    "MM headers differ" = identical(mm_pub$top[1], mm_new$top[1]),
    grepl("^%", mm_pub$top[2]), grepl("^%", mm_new$top[2]),
    mm_pub$dims[1] == length(k_pub), mm_pub$dims[2] == length(s_pub),
    mm_new$dims[1] == length(k_new), mm_new$dims[2] == length(s_new)
)
## The entries of the published and the unifier's files are sorted by row
## (junction), but not by column within a row. The output keeps the entries
## in the order of the unifier's file, with the new column numbers.
stopifnot(
    "Published MM entries are not sorted by row" = !is.unsorted(mm_pub$mm$i),
    "Unifier MM entries are not sorted by row" = !is.unsorted(mm_new$mm$i)
)

## Runs realigned by 06_realign/04_realign_runs.sh that 01_unify.sh used
## (REALIGNED=1). Published ones are replaced samples.
realigned_file <- file.path(dir_new, "realigned_runs.tsv")
realigned <- if (file.exists(realigned_file)) fread(realigned_file) else data.table(run = character(0), realigned_directory = character(0))
## Lines of the realigned STAR file of each realigned run
realigned[, n_junctions_star := vapply(seq_len(.N), function(i) {
    sj <- file.path(realigned_directory[i], paste0(run[i], "!", project, "!grcm38!sra.sjout.zst"))
    stopifnot(file.exists(sj))
    as.integer(system2("bash", c("-c", shQuote(paste("zstd -dc", shQuote(sj), "| wc -l"))), stdout = TRUE))
}, integer(1))]
samples_replaced <- intersect(realigned$run, s_pub)
message(Sys.time(), " Samples replaced: ", paste(samples_replaced, collapse = ", "))

## Every count of the other published samples has to be the same
col_of_pub <- match(s_pub, s_new) ## new column of each published column
a <- mm_pub$mm[, .(i = row_of_pub[i], j = col_of_pub[j], x)]
b <- mm_new$mm[j %in% col_of_pub]
replaced <- data.table()
if (length(samples_replaced) > 0) {
    replaced <- rbindlist(lapply(samples_replaced, function(smp) {
        jj <- match(smp, s_new)
        ap <- a[j == jj]
        bn <- b[j == jj]
        m <- merge(ap, bn, by = c("i", "j"), all = TRUE, suffixes = c("_published", "_new"))
        m_diff <- m[!is.na(x_published) & !is.na(x_new) & x_published != x_new]
        data.table(
            project = project,
            sample = smp,
            n_junctions_published = nrow(ap),
            n_junctions_new = nrow(bn),
            n_junctions_star = realigned$n_junctions_star[match(smp, realigned$run)],
            n_same = sum(!is.na(m$x_published) & !is.na(m$x_new) & m$x_published == m$x_new),
            n_different = sum(!is.na(m$x_published) & !is.na(m$x_new) & m$x_published != m$x_new),
            n_published_only = sum(is.na(m$x_new)),
            n_new_only = sum(is.na(m$x_published)),
            different = if (nrow(m_diff) > 0) paste(paste0(k_new[m_diff$i], " ", m_diff$x_published, " -> ", m_diff$x_new), collapse = "; ") else ""
        )
    }))
    print(replaced)
    stopifnot(
        "Replaced samples with published counts missing from the new files" = all(replaced$n_published_only == 0),
        "Replaced samples with more than 1 different published count" = all(replaced$n_different <= 1),
        "Replaced samples with a different number of junctions than their realigned STAR files" = all(replaced$n_junctions_new == replaced$n_junctions_star)
    )
    fwrite(replaced, file.path(dir_out, "junctions_replaced_samples.tsv"), sep = "\t")
    keep_cols <- col_of_pub[!s_pub %in% samples_replaced]
    a <- a[j %in% keep_cols]
    b <- b[j %in% keep_cols]
}
setkey(a, i, j)
setkey(b, i, j)
d <- merge(a, b, by = c("i", "j"), all = TRUE, suffixes = c("_published", "_new"))
d <- d[is.na(x_published) | is.na(x_new) | x_published != x_new]
n_pub_diff <- nrow(d)
## The only differences allowed are the junctions of the sjout lines that
## 01_unify.sh repaired (repaired_sjout.tsv), whose new count has to be the
## unique plus multi-mapping reads of the repaired line (fields 7 and 8)
## (projects unified before the repair existed have no repaired_sjout.tsv)
repaired_file <- file.path(dir_new, "repaired_sjout.tsv")
repaired <- if (file.exists(repaired_file)) fread(repaired_file, colClasses = "character") else data.table()
if (nrow(repaired) > 0) {
    f <- tstrsplit(repaired$repaired, " ", fixed = TRUE)
    repaired[, `:=`(
        key = paste(f[[1]], f[[2]], f[[3]], c("0" = "?", "1" = "+", "2" = "-")[f[[4]]], sep = ":"),
        j = match(run, s_new),
        x_expected = as.integer(f[[7]]) + as.integer(f[[8]])
    )]
    repaired[, i := match(key, k_new)]
    stopifnot("Repaired junctions not found" = !anyNA(repaired$i), !anyNA(repaired$j))
    d <- merge(d, repaired[, .(i, j, run, line, original, x_expected)], by = c("i", "j"), all.x = TRUE)
    stopifnot("Repaired junctions with an unexpected new count" = all(is.na(d$x_expected) | d$x_new %in% d$x_expected))
    d[, junction := k_new[i]]
    print(d)
    fwrite(d, file.path(dir_out, "junctions_repaired_counts.tsv"), sep = "\t")
    n_pub_diff <- sum(is.na(d$x_expected))
}
n_repaired <- if (nrow(repaired) > 0) sum(!is.na(d$x_expected)) else 0L
n_samples_repaired <- if (nrow(repaired) > 0) uniqueN(d$j[!is.na(d$x_expected)]) else 0L
## Columns (in the unifier's order) with a repaired count
repaired_cols <- if (nrow(repaired) > 0) d$j[!is.na(d$x_expected)] else integer(0)
stopifnot("Published samples have different counts" = identical(n_pub_diff, 0L))
rm(a, b, d)

## Samples missing from the published junction files whose STAR files have
## junctions: each has to be added, or left out by 01_unify.sh (listed in its
## excluded_runs.tsv, for example because its exon sums and BigWig files are
## both incomplete)
star <- fread(here("processed-data", "mouse", "04_explore", "02_junction_samples", "missing_samples.tsv"))
## (the filter is computed outside the brackets: inside them, project would
## be the column of star, not the project of this job)
keep_star <- star$project == project & star$n_junctions > 0
star <- star[keep_star]
star$star_file <- "2020"
## Runs realigned by 06_realign/04_realign_runs.sh (used by 01_unify.sh with
## REALIGNED=1) are checked against their realigned STAR file: the 2020 file
## can be truncated (the one of SRR8066677 in SRP165933 ends in chr17)
k <- match(realigned$run, star$run)
star$n_junctions[k[!is.na(k)]] <- realigned$n_junctions_star[!is.na(k)]
star$star_file[k[!is.na(k)]] <- "realigned"
excluded <- fread(file.path(dir_new, "excluded_runs.tsv"))
expected <- data.table(
    project = project,
    sample = star$run,
    n_junctions_star = star$n_junctions,
    star_file = star$star_file,
    status = ifelse(star$run %in% samples_added, "added", ifelse(star$run %in% excluded$run, "excluded by 01_unify.sh", "missing")),
    reason = excluded$reason[match(star$run, excluded$run)]
)
print(expected)
stopifnot(
    "Samples with STAR junctions neither added nor excluded by 01_unify.sh" = !any(expected$status == "missing"),
    "Added samples that were not missing from the published files" = all(samples_added %in% star$run)
)
fwrite(expected, file.path(dir_out, "junctions_expected_samples.tsv"), sep = "\t")
## Each added sample has as many junctions as its STAR file
n_per_col <- mm_new$mm[x > 0, .N, by = j]
added <- data.table(
    project = project,
    sample = samples_added,
    rail_id = id_new[match(samples_added, s_new)],
    n_junctions = n_per_col$N[match(match(samples_added, s_new), n_per_col$j)],
    n_junctions_star = star$n_junctions[match(samples_added, star$run)],
    star_file = star$star_file[match(samples_added, star$run)]
)
print(added)
stopifnot(
    "Added samples without a STAR junction count" = !anyNA(added$n_junctions_star),
    "Added samples with a different number of junctions than their STAR files" = all(added$n_junctions == added$n_junctions_star)
)

## Nothing to write if no sample was added or replaced and no count was
## repaired: the published files are right
if (length(samples_added) == 0 && length(samples_replaced) == 0 && n_repaired == 0) {
    message(Sys.time(), " No sample added and no count repaired: no files written")
    fwrite(
        data.table(
            project = project, n_samples_published = length(s_pub), n_samples_added = 0L,
            n_junctions_published = length(k_pub), n_junctions_added = length(k_new) - length(k_pub),
            n_counts_published = nrow(mm_pub$mm), n_counts_new = nrow(mm_new$mm),
            n_published_counts_different = n_pub_diff,
        n_counts_repaired = n_repaired
        ),
        file.path(dir_out, "junctions_comparison.tsv"),
        sep = "\t"
    )
    unlink(file.path(dir_out, "release_files_junctions.tsv"))
    quit(save = "no")
}

## Write the 3 files with the recount3 rail_ids and the columns sorted by them
out_mm <- mm_new$mm[, .(i, j = col_of_new[j], x)]
dir_release <- file.path(dir_sync, "release", rel_dir)
dir_complete <- file.path(dir_sync, "complete", rel_dir)
dir.create(dir_release, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_complete, showWarnings = FALSE, recursive = TRUE)
write_gz <- function(write_fun, name) {
    tmp <- file.path(tempdir(), name)
    write_fun(tmp)
    out <- file.path(dir_release, paste0(name, ".gz"))
    stopifnot(system2("pigz", c("-f", "-p", n_threads, "-c", shQuote(tmp)), stdout = out) == 0)
    unlink(tmp)
    out
}
out <- c(
    ID = write_gz(function(f) writeLines(c("rail_id", sort(id_new)), f), paste0(file_base, "ID")),
    RR = write_gz(function(f) writeLines(c(read_lines_gz(new[["RR"]])[1], rr_new), f), paste0(file_base, "RR")),
    MM = write_gz(function(f) {
        writeLines(c(mm_pub$top[1:2], paste(length(k_new), length(s_new), nrow(out_mm), sep = "\t")), f)
        fwrite(out_mm, f, sep = "\t", col.names = FALSE, append = TRUE, nThread = n_threads)
    }, paste0(file_base, "MM"))
)
rm(out_mm)

## Check the new files: Matrix::readMM() reads the MM file with one column
## per rail_id, and the counts of every sample are those of the unifier
check <- readMM(out[["MM"]])
stopifnot(nrow(check) == length(k_new), ncol(check) == length(s_new))
check_ids <- fread(out[["ID"]])$rail_id
unifier <- readMM(new[["MM"]])
stopifnot(identical(check_ids, sort(id_new)))
stopifnot("New MM file differs from the unifier's" = sum(check != unifier[, col_out]) == 0)
rm(check, unifier)

## md5 sums, and copies in complete/
file_info <- rbindlist(lapply(names(out), function(x) {
    f <- out[[x]]
    complete_file <- file.path(dir_complete, basename(f))
    stopifnot(file.copy(f, complete_file, overwrite = TRUE))
    data.table(
        project = project,
        type = "junctions",
        annotation = paste0("ALL.", x),
        file = file.path(rel_dir, basename(f)),
        written = TRUE,
        n_samples = length(s_new),
        n_samples_added = length(samples_added),
        n_samples_changed = length(union(samples_replaced, s_new[unique(repaired_cols)])),
        bytes = file.size(f),
        md5 = unname(tools::md5sum(f)),
        complete_source = "new",
        complete_bytes = file.size(complete_file),
        complete_md5 = unname(tools::md5sum(complete_file))
    )
}))
stopifnot(all(file_info$md5 == file_info$complete_md5))
print(file_info)
fwrite(file_info, file.path(dir_out, "release_files_junctions.tsv"), sep = "\t")
fwrite(added, file.path(dir_out, "junctions_added_samples.tsv"), sep = "\t")
fwrite(
    data.table(
        project = project,
        n_samples_published = length(s_pub),
        n_samples_added = length(samples_added),
        n_junctions_published = length(k_pub),
        n_junctions_added = length(k_new) - length(k_pub),
        n_counts_published = nrow(mm_pub$mm),
        n_counts_new = nrow(mm_new$mm),
        n_published_counts_different = n_pub_diff,
        n_counts_repaired = n_repaired,
        n_samples_replaced = length(samples_replaced),
        n_counts_replaced_samples_published = sum(replaced$n_junctions_published),
        n_counts_replaced_samples_new = sum(replaced$n_junctions_new)
    ),
    file.path(dir_out, "junctions_comparison.tsv"),
    sep = "\t"
)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
