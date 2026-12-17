## Summarize the per-run scan of the human SRA samples: 01_scan_runs.sh (one
## row per finished attempt of each backup directory of each sample; the runs
## with several finished attempts were scanned again, attempt by attempt, into
## runs.multi_attempt.tsv) and 02_check_sjout_ends.sh (the STAR junction files
## that end before the unplaced contigs), with 04_star_splices.sh for the
## ones that may be cut short. Writes, to
## processed-data/human/03_per_run/05_summarize_scan/:
## * attempts.tsv.gz: one row per finished attempt (or per sample without
##   one), with its status and, for problems, the reasons. Some finished
##   attempts have a done marker but no directory: only the directory of
##   another attempt of the run was backed up. They are left out of the
##   status of their sample.
## * samples.tsv.gz: one row per sample of 00_list_samples, with its status:
##   - "no backup, added after 2020": the projects whose files were made
##     after 2020, which have no data at JHPCE.
##   - "no backup" and "no finished attempt": other samples that could not
##     be checked.
##   - "complete": every finished attempt has both exon count files with the
##     2,158,139 disjoint exons, a bamcount_auc.tsv with reads, a STAR
##     junction file without malformed lines that is not cut short.
##   - "no reads aligned": both exon files are empty and bamcount saw no
##     bases, so the published sums are 0, as they should.
##   - "problem": anything else, with the reasons.
##   - "attempts differ": the finished attempts of a run disagree.
## * problems.tsv: the samples whose status is "problem" or "attempts differ".
## * per_project.tsv: the number of samples of each project by status.
## * summary.tsv: the number of samples and projects by status.
##
## A STAR junction file may be cut short (the rule used for mouse, in
## code/mouse/06_realign/08_list_cut_sjout.sh) if it ends in chr1 to chrX and
## bamcount saw more than 100 reads with junctions in later chromosomes from
## chr1 to chrM. In human, this also flags samples with few or targeted
## junctions, so such a file is cut short only if, in addition, STAR's log
## counts at least 1,000 splices and the share of them in the file (from
## 04_star_splices.sh) is less than half the median of its project.
##
## Run it after 01_scan_runs.sh, 02_check_sjout_ends.sh and
## 04_star_splices.sh, from this directory: Rscript 05_summarize_scan.R
## For GTEx (the results of those scripts with SOURCE=gtex, written to
## 05_summarize_scan_gtex): Rscript 05_summarize_scan.R gtex
## For TCGA: Rscript 05_summarize_scan.R tcga
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and summarizing the tables
library("sessioninfo") ## for reproducibility information

source_name <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(source_name)) source_name <- "sra"
stopifnot(source_name %in% c("sra", "gtex", "tcga"))
message("Source: ", source_name)
sfx <- if (source_name == "sra") "" else paste0("_", source_name)
dir_scan <- here("processed-data", "human", "03_per_run", paste0("01_scan_runs", sfx))
dir_ends <- here("processed-data", "human", "03_per_run", paste0("02_check_sjout_ends", sfx))
dir_splices <- here("processed-data", "human", "03_per_run", paste0("04_star_splices", sfx))
dir_out <- here("processed-data", "human", "03_per_run", paste0("05_summarize_scan", sfx))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
n_exons <- 2158139L

## Samples and chromosome order of the STAR index
samples <- fread(here("processed-data", "human", "03_per_run", "00_list_samples", paste0("samples_", source_name, ".tsv.gz")),
    colClasses = "character"
)
chr_names <- readLines(here("raw-data", "recount3", "monorail-external", "hg38", "star_idx", "chrName.txt"))
stopifnot(identical(chr_names[23:25], c("chrX", "chrY", "chrM")))

## Projects whose files were made after 2020 (01_published/01_check_headers)
dir_headers <- here("processed-data", "human", "01_published", "01_check_headers")
headers <- rbindlist(lapply(
    list.files(dir_headers, pattern = "^headers\\.[0-9]+\\.tsv$", full.names = TRUE),
    fread,
    colClasses = list(character = c("project", "date_generated"))
))
added <- headers[file_source == "sra" & substr(date_generated, 1, 4) > "2020", unique(project)]
message("SRA projects with files made after 2020: ", length(added))

## Scan results: the 100 tasks, with the runs of runs.multi_attempt.tsv (if
## any) replaced by their rows there
n_tasks <- 100
f_runs <- file.path(dir_scan, paste0("runs.", seq_len(n_tasks), ".tsv"))
f_multi <- file.path(dir_scan, "runs.multi_attempt.tsv")
stopifnot(all(file.exists(f_runs)))
read_runs <- function(f) fread(f, colClasses = "character", na.strings = "NA")
runs <- rbindlist(lapply(f_runs, read_runs))
if (file.exists(f_multi)) {
    multi <- read_runs(f_multi)
    multi_runs <- fread(file.path(dir_scan, "multi_attempt_samples.tsv"), header = FALSE, colClasses = "character")$V3
    stopifnot(setequal(multi$run, multi_runs))
    runs <- rbind(runs[!run %in% multi_runs], multi)
}
stopifnot(setequal(runs$run, samples$run), !anyNA(runs$n_backup_dirs))
num_cols <- c(
    "n_backup_dirs", "n_finished_attempts", "exon_all_rows", "exon_unique_rows",
    "sjout_lines", "sjout_malformed"
)
runs[, (num_cols) := lapply(.SD, as.integer), .SDcols = num_cols]
runs[, auc := suppressWarnings(as.numeric(auc_all_reads_all_bases))]
message("Rows: ", nrow(runs), ", samples: ", uniqueN(runs$run))

## STAR junction files that end before the unplaced contigs
f_ends <- list.files(dir_ends, pattern = "^sjout_ends\\.[0-9]+\\.tsv$", full.names = TRUE)
stopifnot(length(f_ends) == 50)
ends <- rbindlist(lapply(f_ends, fread, colClasses = "character"))
ends[, after_main := suppressWarnings(as.integer(bamcount_jx_reads_after_main))]
ends[, flagged := match(last_chromosome, chr_names) <= 23 & !is.na(after_main) & after_main > 100]
## Share of STAR's splices in the file, and its median in the project
f_ratios <- file.path(dir_splices, "ratios.tsv")
ratios <- if (file.exists(f_ratios)) {
    fread(f_ratios, colClasses = list(character = c("project", "run", "attempt")))
} else {
    data.table(project = character(), run = character(), backup_dir = character(), attempt = character(), star_splices_total = integer(), ratio = numeric())
}
ratios[, project_median := median(ratio, na.rm = TRUE), by = project]
ends <- merge(ends, ratios[, .(project, run, backup_dir, attempt, star_splices_total, ratio, project_median)],
    by = c("project", "run", "backup_dir", "attempt"), all.x = TRUE, sort = FALSE
)
stopifnot(ends[flagged == TRUE, !anyNA(ratio)])
ends[, cut := flagged & star_splices_total >= 1000 & ratio < project_median / 2]
message("STAR junction files checked for their end: ", nrow(ends), ", flagged by the mouse rule: ", sum(ends$flagged), ", cut short: ", sum(ends$cut))
print(ends[flagged == TRUE, .(project, run, last_chromosome, sjout_lines, bamcount_jx_reads, after_main, star_splices_total, ratio, project_median, cut)])
runs <- merge(runs,
    ends[, .(project, run, backup_dir, attempt,
        sjout_cut = cut,
        sjout_end = ifelse(bamcount_jx_reads == "no bamcount_jx file",
            paste0("ends in ", last_chromosome, "; no bamcount_jx file"),
            paste0(
                "ends in ", last_chromosome, ", bamcount_jx has ", bamcount_jx_reads_after_main,
                " reads with junctions in later chromosomes from chr1 to chrM, and it has ",
                round(100 * ratio), "% of the splices in STAR's log (median of the project: ",
                round(100 * project_median), "%)"
            )
        )
    )],
    by = c("project", "run", "backup_dir", "attempt"), all.x = TRUE, sort = FALSE
)
stopifnot(nrow(ends) == runs[!is.na(sjout_cut), .N])
runs[is.na(sjout_cut), sjout_cut := FALSE]

## Status of each row
runs[, reasons := ""]
add_reason <- function(keep, text) {
    i <- which(keep)
    runs[i, reasons := paste0(reasons, ifelse(reasons == "", "", "; "), text[i])]
}
checked <- runs[, n_finished_attempts > 0]
add_reason(checked & runs$exon_all_status != "ok", paste("all exon file:", runs$exon_all_status))
add_reason(checked & runs$exon_unique_status != "ok", paste("unique exon file:", runs$exon_unique_status))
add_reason(checked & runs$exon_all_status == "ok" & !runs$exon_all_rows %in% c(0L, n_exons), paste("all exon file has", runs$exon_all_rows, "rows"))
add_reason(checked & runs$exon_unique_status == "ok" & !runs$exon_unique_rows %in% c(0L, n_exons), paste("unique exon file has", runs$exon_unique_rows, "rows"))
add_reason(checked & runs$exon_all_rows == n_exons & runs$exon_all_coordinates_match != "yes", "all exon file has other coordinates")
add_reason(checked & runs$exon_unique_rows == n_exons & runs$exon_unique_coordinates_match != "yes", "unique exon file has other coordinates")
add_reason(checked & is.na(runs$auc), paste("bamcount_auc.tsv:", ifelse(is.na(runs$auc_all_reads_all_bases), "missing", runs$auc_all_reads_all_bases)))
add_reason(checked & runs$sjout_status != "ok", paste("STAR junction file:", runs$sjout_status))
add_reason(checked & runs$sjout_status == "ok" & runs$sjout_malformed > 0,
    paste0("STAR junction file has ", runs$sjout_malformed, " malformed lines (first at line ", runs$sjout_first_malformed_line_number, ")")
)
add_reason(checked & runs$sjout_cut, paste("STAR junction file is cut short: it", runs$sjout_end))
add_reason(checked & runs$sjout_cut == FALSE & grepl("no bamcount_jx", runs$sjout_end), "no bamcount_jx file to check the end of the STAR junction file")
empty <- runs[, exon_all_rows == 0L & exon_unique_rows == 0L & !is.na(auc) & auc == 0]
## Some runs have a *_att*.done marker for an attempt whose directory was not
## backed up (only the directory of another attempt was), so all its files
## are missing
runs[, no_folder := FALSE]
runs[checked & exon_all_status == "missing" & exon_unique_status == "missing" & sjout_status == "missing" & is.na(auc_all_reads_all_bases),
    no_folder := !dir.exists(file.path(backup_dir, attempt))]
message("Finished attempts without a directory: ", sum(runs$no_folder))
runs[, status := fcase(
    n_backup_dirs == 0L & project %in% added, "no backup, added after 2020",
    n_backup_dirs == 0L, "no backup",
    n_finished_attempts == 0L, "no finished attempt",
    no_folder, "done marker without a directory",
    reasons == "" & empty, "no reads aligned",
    reasons == "" & exon_all_rows == n_exons & auc > 0, "complete",
    default = "problem"
)]
runs[status == "problem" & reasons == "", reasons := "other"]
fwrite(runs, file.path(dir_out, "attempts.tsv.gz"), sep = "\t")
print(runs[, .N, by = status])

## Status of each sample: the one of its rows, if they agree, leaving out
## the done markers without a directory, and the backup directories without a
## finished attempt, when the sample has other rows
skip <- runs[, no_folder | (n_backup_dirs > 0L & n_finished_attempts == 0L)]
by_sample <- runs[!(skip & run %in% runs[!skip, run]), .(
    n_rows = .N,
    n_backup_dirs = n_backup_dirs[1],
    n_finished_attempts = sum(!is.na(attempt)),
    status = if (uniqueN(status) == 1) status[1] else "attempts differ",
    n_auc = uniqueN(auc[!is.na(auc)]),
    reasons = paste(unique(paste0(status, ifelse(reasons == "", "", paste0(": ", reasons)),
        ifelse(is.na(attempt), "", paste0(" (", attempt, ")"))
    )[status %in% c("problem", "no finished attempt") | uniqueN(status) > 1]), collapse = " | ")
), by = .(project, run, rail_id)]
stopifnot(nrow(by_sample) == nrow(samples))
fwrite(by_sample, file.path(dir_out, "samples.tsv.gz"), sep = "\t")
message("Complete samples whose finished attempts have different AUCs: ", by_sample[status == "complete" & n_auc > 1, .N])

problems <- by_sample[status %in% c("problem", "attempts differ")]
fwrite(problems, file.path(dir_out, "problems.tsv"), sep = "\t")
message("Samples with problems: ", nrow(problems), " in ", uniqueN(problems$project), " projects")
print(problems)

per_project <- dcast(by_sample, project ~ status, fun.aggregate = length, value.var = "run")
fwrite(per_project, file.path(dir_out, "per_project.tsv"), sep = "\t")

summary_status <- by_sample[, .(samples = .N, projects = uniqueN(project)), by = status][order(-samples)]
fwrite(summary_status, file.path(dir_out, "summary.tsv"), sep = "\t")
print(summary_status)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
