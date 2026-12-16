## Summarize the results of 01_check_headers.sh, which compared the samples
## of each recount3 human project's metadata with the samples of its 12 gene
## and exon files and its junction ALL.ID file. Writes, to
## processed-data/human/01_published/02_summarize_headers/:
## * problems.tsv: the files whose download failed, or with samples missing,
##   extra or duplicated, and the metadata files whose number of samples
##   differs from available_projects().
## * per_project.tsv: one row per project, with its number of samples, how
##   many of its 14 files have problems and which ones, and the number of
##   samples missing from any of its gene or exon files and from its
##   junction file.
## * by_source.tsv: the same by source.
## * dates.tsv: the number of files by source, type and year of their
##   ##date.generated line, to see which projects were remade after 2020.
##
## Run it after all the tasks of 01_check_headers.sh, from this directory:
##   Rscript 02_summarize_headers.R
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and summarizing the tables
library("sessioninfo") ## for reproducibility information

dir_check <- here("processed-data", "human", "01_published", "01_check_headers")
dir_out <- here("processed-data", "human", "01_published", "02_summarize_headers")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

proj <- fread(here("processed-data", "human", "01_published", "00_list_projects", "projects.tsv"))

## All the tasks finished
n_tasks <- 50
f_headers <- file.path(dir_check, paste0("headers.", seq_len(n_tasks), ".tsv"))
f_samples <- file.path(dir_check, paste0("samples.", seq_len(n_tasks), ".tsv"))
stopifnot(all(file.exists(f_headers)), all(file.exists(f_samples)))
headers <- rbindlist(lapply(f_headers, fread, colClasses = list(character = c("project", "date_generated"))))
samples <- rbindlist(lapply(f_samples, fread, colClasses = list(character = c("project", "rail_id", "external_id"))))

## Every project has its 14 rows
files <- c(
    "metadata",
    paste0(rep(c("gene_sums.", "exon_sums."), 6), rep(c("G026", "G029", "F006", "R109", "ERCC", "SIRV"), each = 2)),
    "junctions.ALL.ID"
)
stopifnot(
    setequal(headers$project, proj$project),
    headers[, .N, by = project][, all(N == length(files))],
    headers[, setequal(file, files), by = project][, all(V1)]
)
message("Projects: ", uniqueN(headers$project), ", files: ", nrow(headers))
message("MB downloaded: ", round(sum(headers$bytes_downloaded) / 1e6, 1))
print(headers[, .N, by = status])

## Files with problems
headers[, problem := status != "ok" |
    (file == "metadata" & n_missing != 0) |
    (file != "metadata" & (n_duplicated > 0 | n_missing > 0 | n_extra > 0))]
problems <- headers[problem == TRUE, !"problem"]
fwrite(problems, file.path(dir_out, "problems.tsv"), sep = "\t")
message("Files with problems: ", nrow(problems), " in ", uniqueN(problems$project), " projects")
print(problems[, .N, by = .(file_source, file, status)])

## Samples missing from any gene or exon file, and from the junction file
missing <- samples[problem == "missing", .(
    n_missing_counts = uniqueN(rail_id[file != "junctions.ALL.ID"]),
    n_missing_junctions = uniqueN(rail_id[file == "junctions.ALL.ID"])
), by = project]

per_project <- headers[, .(
    n_available = n_available[file == "metadata"],
    n_metadata = n_metadata[file == "metadata"],
    n_files_with_problems = sum(problem),
    files_with_problems = paste(file[problem], collapse = ",")
), by = .(project, file_source)]
per_project <- merge(per_project, missing, by = "project", all.x = TRUE, sort = FALSE)
per_project[is.na(n_missing_counts), `:=`(n_missing_counts = 0L, n_missing_junctions = 0L)]
fwrite(per_project, file.path(dir_out, "per_project.tsv"), sep = "\t")

by_source <- per_project[, .(
    projects = .N,
    samples_available = sum(n_available),
    samples_metadata = sum(n_metadata, na.rm = TRUE),
    projects_with_problems = sum(n_files_with_problems > 0),
    samples_missing_counts = sum(n_missing_counts),
    samples_missing_junctions = sum(n_missing_junctions)
), by = file_source]
fwrite(by_source, file.path(dir_out, "by_source.tsv"), sep = "\t")
print(by_source)

## Years in which the gene and exon files were made
dates <- headers[file != "metadata" & file != "junctions.ALL.ID", .(
    files = .N,
    projects = uniqueN(project)
), by = .(file_source, type = sub("\\..*", "", file), year = substr(date_generated, 1, 4))]
setorder(dates, file_source, type, year)
fwrite(dates, file.path(dir_out, "dates.tsv"), sep = "\t")
print(dates)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
