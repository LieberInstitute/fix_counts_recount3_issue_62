## Phase 2 of human_plan.md, fix 3: replace the junctions of SRR6757165 in
## the published SRP133209 junction files with those of its realigned STAR
## file (01_realign_SRR6757165.sh, unified alone by 03_unify_SRR6757165.sh).
## This is a copy of code/mouse/05_junctions/04_patch_junctions.R (the mouse
## version, described below), with the human paths and the hg38 file names.
## Its outputs go to processed-data/human/07_realign/04_patch_junctions/
## (release/ and complete/ not in git; comparisons/ in git).
##
## Usage: Rscript 04_patch_junctions.R SRP133209 SRR6757165
##
## The mouse version:
##
## Replace the junction counts of one published sample in the published
## recount3 junction files of a project, without reading the whole files into
## memory. 01_sync_junctions.R does this (and more) for projects whose junction
## files fit in memory; the published MM file of SRP150473 (28,650 samples) is
## 3.9 GB compressed, so for it only the sample whose STAR junction file was
## cut off (SRR7319229, see 06_realign/08_list_cut_sjout.sh) is replaced.
##
## Inputs:
## * the published ID, RR and MM files of the project
## * the junction files of the sample alone, from 02_unify/01_unify.sh with
##   ONLY_RUNS=<run>, REALIGNED=1 and WITH_JUNCTIONS=1
##   (05_junctions/01_unify_junctions/<lo>/<project>_only_<run>)
##
## RR: the RR line of a junction (coordinates, strand, motifs and annotation)
## does not depend on the other samples, so every junction of the sample that
## is in the published RR file has to have the same line there. The
## sample's other junctions are new rows, inserted in the order of the
## published files: chromosome (in byte order), start, end and strand.
##
## MM: the published entries are streamed in their order (sorted by row),
## with the new row numbers. The entries of the sample are dropped and its
## new entries are written instead, in row order. The other samples keep
## all their entries and counts.
##
## Checks, as for the replaced samples of 01_sync_junctions.R: every
## published count of the sample is in its new counts, all but at most one
## (the glued last line of its 2020 STAR file) with the same value, and it
## has as many junctions as its realigned STAR file. The published RR lines
## are kept as they are and in the same order, and the other samples have
## the same number of entries and the same total count as published.
##
## Outputs: the 3 files in release/ and complete/ of
## processed-data/mouse/03_sync/01_sync_to_recount3, and
## comparisons/<lo>/<project>/{release_files_junctions,junctions_comparison,junctions_replaced_samples}.tsv
## like 01_sync_junctions.R.
##
## Usage: Rscript 04_patch_junctions.R SRP150473 SRR7319229

library("here")
library("data.table")
library("sessioninfo")

args <- commandArgs(trailingOnly = TRUE)
project <- args[1]
run <- args[2]
stopifnot(grepl("^[A-Z]RP[0-9]+$", project), grepl("^[A-Z]RR[0-9]+$", run))
lo <- substr(project, nchar(project) - 1, nchar(project))
message(Sys.time(), " Project: ", project, ", sample: ", run)

dir_new <- here("processed-data", "human", "07_realign", paste0("03_unify_", run))
stopifnot(file.exists(file.path(dir_new, "01_unify_done.txt")))
## OUT_DIR (a full path) writes the outputs there instead, to check this
## script against 01_sync_junctions.R on a small project
dir_sync <- Sys.getenv("OUT_DIR", here("processed-data", "human", "07_realign", "04_patch_junctions"))
dir_out <- file.path(dir_sync, "comparisons", lo, project)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
## Temporary files (the published MM file of SRP150473 is 3.9 GB)
tmp <- file.path(dir_sync, paste0("tmp_", project, "_", run))
dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
setDTthreads(n_threads)

recount3_url <- "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra"
file_base <- paste0("sra.junctions.", project, ".ALL.")
rel_dir <- file.path("human", "data_sources", "sra", "junctions", lo, project)

## duffel.rail.bio sometimes answers 404 for files that exist, so downloads
## are retried
download <- function(url, tries = 5) {
    f <- file.path(tmp, basename(url))
    for (i in seq_len(tries)) {
        ok <- system2("curl", c("-sSfL", "-o", shQuote(f), shQuote(url))) == 0
        if (ok) return(f)
        message(Sys.time(), " Download failed (try ", i, " of ", tries, "): ", url)
        Sys.sleep(30 * i)
    }
    stop("Could not download ", url)
}
pub <- vapply(c("ID", "RR", "MM"), function(x) download(paste(recount3_url, "junctions", lo, project, paste0(file_base, x, ".gz"), sep = "/")), character(1))
new <- vapply(c("ID", "RR", "MM"), function(x) file.path(dir_new, "junctions", paste0(file_base, x, ".gz")), character(1))
stopifnot(all(file.exists(new)))
message(Sys.time(), " Downloaded the published files")

## The column of the sample in the published files
md <- fread(download(paste(recount3_url, "metadata", lo, project, paste0("sra.recount_project.", project, ".MD.gz"), sep = "/")))
id_pub <- fread(pub[["ID"]])$rail_id
rail_id <- md$rail_id[md$external_id == run]
stopifnot(length(rail_id) == 1)
j_pub <- match(rail_id, id_pub)
stopifnot("Sample not in the published files" = !is.na(j_pub))
## The sample's realigned STAR file
realigned <- fread(file.path(dir_new, "realigned_runs.tsv"))
stopifnot(identical(realigned$run, run))
sj <- file.path(realigned$realigned_directory, paste0(run, "!", project, "!hg38!sra.sjout.zst"))
n_junctions_star <- as.integer(system2("bash", c("-c", shQuote(paste("zstd -dc", shQuote(sj), "| wc -l"))), stdout = TRUE))

## RR files
read_lines_gz <- function(f) {
    con <- pipe(paste("pigz -dc", shQuote(f)))
    on.exit(close(con))
    readLines(con)
}
rr_pub <- read_lines_gz(pub[["RR"]])
rr_new <- read_lines_gz(new[["RR"]])
stopifnot("RR headers differ" = identical(rr_pub[1], rr_new[1]))
rr_header <- rr_pub[1]
rr_pub <- rr_pub[-1]
rr_new <- rr_new[-1]
rr_fields <- function(lines) {
    x <- tstrsplit(lines, "\t", fixed = TRUE, keep = c(1, 2, 3, 5))
    data.table(chr = x[[1]], start = as.numeric(x[[2]]), end = as.numeric(x[[3]]), strand = x[[4]])
}
f_pub <- rr_fields(rr_pub)
f_new <- rr_fields(rr_new)
key <- function(f) paste(f$chr, f$start, f$end, f$strand, sep = ":")
k_pub <- key(f_pub)
k_new <- key(f_new)
stopifnot(!anyDuplicated(k_pub), !anyDuplicated(k_new))
## Sort order of the published files
sort_order <- function(f) {
    o <- f[, .(chr_rank = match(chr, sort(unique(chr), method = "radix")), start, end, strand)]
    o[, idx := .I]
    setorder(o, chr_rank, start, end, strand)
    o$idx
}
stopifnot("Published RR rows are not in the expected order" = identical(sort_order(f_pub), seq_along(k_pub)))
in_pub <- k_new %in% k_pub
stopifnot("Junctions of the sample with a different RR line than published" = identical(rr_new[in_pub], rr_pub[match(k_new[in_pub], k_pub)]))
## Merged rows: the published ones and the sample's new ones, sorted
rr_out <- c(rr_pub, rr_new[!in_pub])
f_out <- rbind(f_pub, f_new[!in_pub])
o <- sort_order(f_out)
rr_out <- rr_out[o]
k_out <- key(f_out)[o]
row_of_pub <- match(k_pub, k_out)
row_of_new <- match(k_new, k_out)
stopifnot(!is.unsorted(row_of_pub, strictly = TRUE), !anyNA(row_of_new))
message(Sys.time(), " ", length(k_pub), " published junctions, ", sum(!in_pub), " new ones")
rm(f_pub, f_new, f_out)

## The sample's new counts, with the output rows (the unifier's MM file of
## one sample is small)
mm_dims <- function(f) {
    con <- pipe(paste("pigz -dc", shQuote(f), "| head -n 3"))
    top <- readLines(con)
    close(con)
    list(top = top, dims = as.numeric(strsplit(trimws(top[3]), "[[:space:]]+")[[1]]))
}
pub_top <- mm_dims(pub[["MM"]])
new_top <- mm_dims(new[["MM"]])
stopifnot(
    "MM headers differ" = identical(pub_top$top[1], new_top$top[1]),
    pub_top$dims[1] == length(k_pub), pub_top$dims[2] == length(id_pub),
    new_top$dims[1] == length(k_new), new_top$dims[2] == 1
)
mm_sample <- fread(cmd = paste("pigz -dc", shQuote(new[["MM"]])), skip = 3, header = FALSE, col.names = c("i", "j", "x"))
stopifnot(nrow(mm_sample) == new_top$dims[3])
mm_sample[, i := row_of_new[i]]
setorder(mm_sample, i)
stopifnot("Sample with a different number of junctions than its realigned STAR file" = nrow(mm_sample) == n_junctions_star)

## Pass 1 over the published MM file: the published entries of the sample,
## and the number and total count of the other entries
old_sample_file <- file.path(tmp, "published_sample_entries.txt")
stats_file <- file.path(tmp, "published_stats.txt")
awk_pass1 <- r"(
FNR <= 3 { next }
$2 == J { print $1 "\t" $3 > OLD; n_old++; next }
{ n_other++; sum_other += $3 }
END { printf "%.0f\t%.0f\t%.0f\n", n_old, n_other, sum_other > STATS }
)"
run_bash <- function(cmd) stopifnot(system2("bash", c("-c", shQuote(paste("set -o pipefail;", cmd)))) == 0)
message(Sys.time(), " Pass 1 over the published MM file")
run_bash(paste0(
    "pigz -dc ", shQuote(pub[["MM"]]), " | awk -F'\\t' -v J=", j_pub,
    " -v OLD=", shQuote(old_sample_file), " -v STATS=", shQuote(stats_file), " ", shQuote(awk_pass1)
))
pub_stats <- setNames(scan(stats_file, quiet = TRUE), c("n_old", "n_other", "sum_other"))
stopifnot(pub_stats[["n_old"]] + pub_stats[["n_other"]] == pub_top$dims[3])

## Checks of the sample: its published counts are in its new ones
old <- fread(old_sample_file, header = FALSE, col.names = c("i", "x"))
stopifnot(nrow(old) == pub_stats[["n_old"]])
old[, i := row_of_pub[i]]
m <- merge(old, mm_sample[, .(i, x)], by = "i", all = TRUE, suffixes = c("_published", "_new"))
m_diff <- m[!is.na(x_published) & !is.na(x_new) & x_published != x_new]
replaced <- data.table(
    project = project,
    sample = run,
    n_junctions_published = nrow(old),
    n_junctions_new = nrow(mm_sample),
    n_junctions_star = n_junctions_star,
    n_same = sum(!is.na(m$x_published) & !is.na(m$x_new) & m$x_published == m$x_new),
    n_different = nrow(m_diff),
    n_published_only = sum(is.na(m$x_new)),
    n_new_only = sum(is.na(m$x_published)),
    different = if (nrow(m_diff) > 0) paste(paste0(k_out[m_diff$i], " ", m_diff$x_published, " -> ", m_diff$x_new), collapse = "; ") else ""
)
print(replaced)
stopifnot(
    "Published counts of the sample missing from its new counts" = replaced$n_published_only == 0,
    "More than 1 different published count of the sample" = replaced$n_different <= 1
)
n_out <- pub_stats[["n_other"]] + nrow(mm_sample)

## Pass 2: the output MM file, in one gzip stream. The published entries with
## their new row numbers, except those of the sample, whose new entries are
## added in row order (after the published entries of the same row).
dir_release <- file.path(dir_sync, "release", rel_dir)
dir_complete <- file.path(dir_sync, "complete", rel_dir)
dir.create(dir_release, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_complete, showWarnings = FALSE, recursive = TRUE)
out <- c(
    ID = file.path(dir_release, paste0(file_base, "ID.gz")),
    RR = file.path(dir_release, paste0(file_base, "RR.gz")),
    MM = file.path(dir_release, paste0(file_base, "MM.gz"))
)
map_file <- file.path(tmp, "row_map.txt")
writeLines(as.character(row_of_pub), map_file)
sample_file <- file.path(tmp, "sample_entries.txt")
fwrite(mm_sample[, .(i, x)], sample_file, sep = "\t", col.names = FALSE)
mm_head <- file.path(tmp, "mm_head.txt")
writeLines(c(pub_top$top[1:2], paste(length(k_out), length(id_pub), format(n_out, scientific = FALSE), sep = "\t")), mm_head)
awk_pass2 <- r"(
FILENAME == MAP { map[FNR] = $1; next }
FILENAME == SAMPLE { si[++ns] = $1; sx[ns] = $2; next }
FNR <= 3 { next }
{
    r = map[$1] + 0
    if (r == 0) { print "row without a new number: " $1 > "/dev/stderr"; exit 1 }
    if (r < prev) { print "published entries not sorted by row" > "/dev/stderr"; exit 1 }
    prev = r
    while (k < ns && si[k + 1] + 0 < r) { k++; print si[k] "\t" J "\t" sx[k] }
    if ($2 == J) next
    print r "\t" $2 "\t" $3
}
END { while (k < ns) { k++; print si[k] "\t" J "\t" sx[k] } }
)"
message(Sys.time(), " Pass 2: writing the MM file")
run_bash(paste0(
    "{ cat ", shQuote(mm_head), "; pigz -dc ", shQuote(pub[["MM"]]), " | awk -F'\\t' -v J=", j_pub,
    " -v MAP=", shQuote(map_file), " -v SAMPLE=", shQuote(sample_file), " ", shQuote(awk_pass2),
    " ", shQuote(map_file), " ", shQuote(sample_file), " -; } | pigz -p ", n_threads, " > ", shQuote(out[["MM"]])
))
## RR and ID files
writeLines(c(rr_header, rr_out), file.path(tmp, "rr.txt"))
run_bash(paste("pigz -p", n_threads, "-c", shQuote(file.path(tmp, "rr.txt")), ">", shQuote(out[["RR"]])))
run_bash(paste("pigz -dc", shQuote(pub[["ID"]]), "| pigz -p", n_threads, ">", shQuote(out[["ID"]])))
stopifnot(identical(fread(out[["ID"]])$rail_id, id_pub))
stopifnot(identical(read_lines_gz(out[["RR"]]), c(rr_header, rr_out)))

## Pass 3 over the written MM file: its header, its entries sorted by row and
## within its dimensions, the other samples with the same number of entries
## and total count as published, and the sample with its new entries
check_file <- file.path(tmp, "output_stats.txt")
sample_out_file <- file.path(tmp, "output_sample_entries.txt")
awk_pass3 <- r"(
FNR == 3 { nr = $1; nc = $2; nnz = $3; next }
FNR <= 3 { next }
{
    n++
    if ($1 < p) bad++
    p = $1
    if ($1 < 1 || $1 > nr || $2 < 1 || $2 > nc) out++
    if ($2 == J) { print $1 "\t" $3 > SOUT; next }
    n_other++; sum_other += $3
}
END { printf "%.0f\t%.0f\t%.0f\t%.0f\t%.0f\t%.0f\n", nnz, n, bad, out, n_other, sum_other > STATS }
)"
message(Sys.time(), " Pass 3: checking the MM file")
run_bash(paste0(
    "pigz -dc ", shQuote(out[["MM"]]), " | awk -F'\\t' -v J=", j_pub,
    " -v SOUT=", shQuote(sample_out_file), " -v STATS=", shQuote(check_file), " ", shQuote(awk_pass3)
))
chk <- setNames(scan(check_file, quiet = TRUE), c("nnz", "n", "unsorted", "out_of_range", "n_other", "sum_other"))
print(chk)
sample_out <- fread(sample_out_file, header = FALSE, col.names = c("i", "x"))
stopifnot(
    "Output MM header count" = chk[["nnz"]] == n_out,
    "Output MM entries" = chk[["n"]] == n_out,
    "Output MM entries not sorted by row" = chk[["unsorted"]] == 0,
    "Output MM entries out of range" = chk[["out_of_range"]] == 0,
    "Other samples' entries" = chk[["n_other"]] == pub_stats[["n_other"]],
    "Other samples' total count" = chk[["sum_other"]] == pub_stats[["sum_other"]],
    "Sample's output entries" = identical(sample_out$i, mm_sample$i) && identical(as.numeric(sample_out$x), as.numeric(mm_sample$x))
)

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
        n_samples = length(id_pub),
        n_samples_added = 0L,
        n_samples_changed = 1L,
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
fwrite(replaced, file.path(dir_out, "junctions_replaced_samples.tsv"), sep = "\t")
fwrite(
    data.table(
        project = project,
        n_samples_published = length(id_pub),
        n_samples_added = 0L,
        n_junctions_published = length(k_pub),
        n_junctions_added = length(k_out) - length(k_pub),
        n_counts_published = pub_top$dims[3],
        n_counts_new = n_out,
        n_published_counts_different = 0L,
        n_counts_repaired = 0L,
        n_samples_replaced = 1L,
        n_counts_replaced_samples_published = nrow(old),
        n_counts_replaced_samples_new = nrow(mm_sample)
    ),
    file.path(dir_out, "junctions_comparison.tsv"),
    sep = "\t"
)

unlink(tmp, recursive = TRUE)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
