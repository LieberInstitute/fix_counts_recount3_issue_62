## List the recount3 human projects and the URLs of their published files,
## for the checks of the published files (01_check_headers.sh). Writes
## processed-data/human/01_published/00_list_projects/projects.tsv with one
## row per project and its source (sra, gtex, tcga, ANSWER_ALS, TARGET_ALS,
## ega or LIBD), number of samples in available_projects(), the low-order
## directory, and the URL of its data source directory. The scripts build
## the file URLs from them, as recount3::locate_url() does, which this script
## checks on some projects of every source.
##
## The URLs are on the AWS mirror (recount-opendata), to keep the load off
## the IDIES mirror (duffel.rail.bio).
##
## Run it from this directory:
##   Rscript 00_list_projects.R
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("recount3") ## for the list of projects and their file URLs
library("sessioninfo") ## for reproducibility information

## Define the output directory
dir_out <- here("processed-data", "human", "01_published", "00_list_projects")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

recount3_url <- "https://recount-opendata.s3.amazonaws.com/recount3/release"
options(recount3_url = recount3_url)

## All human projects
proj <- as.data.frame(available_projects(organism = "human"))
proj <- proj[, c("project", "file_source", "project_home", "n_samples")]
stopifnot(!anyDuplicated(proj$project), proj$project_home == paste0("data_sources/", proj$file_source))
proj$lo <- substr(proj$project, nchar(proj$project) - 1, nchar(proj$project))
proj$base_url <- paste(recount3_url, "human", proj$project_home, sep = "/")
print(table(proj$file_source))
message("Projects: ", nrow(proj), ", samples: ", sum(proj$n_samples))

## The file name codes of the annotations
annotations <- c(
    gencode_v26 = "G026", gencode_v29 = "G029", fantom6_cat = "F006",
    refseq = "R109", ercc = "ERCC", sirv = "SIRV"
)
stopifnot(identical(sort(names(annotations)), sort(annotation_options("human"))))

## The URLs built as the scripts build them
build_urls <- function(x) {
    dir <- function(type) paste(x$base_url, type, x$lo, x$project, sep = "/")
    c(
        unlist(lapply(annotations, function(a) {
            c(
                paste0(dir("gene_sums"), "/", x$file_source, ".gene_sums.", x$project, ".", a, ".gz"),
                paste0(dir("exon_sums"), "/", x$file_source, ".exon_sums.", x$project, ".", a, ".gz")
            )
        })),
        paste0(dir("junctions"), "/", x$file_source, ".junctions.", x$project, ".ALL.ID.gz"),
        paste0(dir("metadata"), "/", x$file_source, ".recount_project.", x$project, ".MD.gz")
    )
}

## The same URLs from recount3
recount3_urls <- function(x) {
    locate <- function(type, annotation = "gencode_v26") {
        unname(locate_url(x$project, x$project_home, type = type, organism = "human", annotation = annotation))
    }
    c(
        unlist(lapply(names(annotations), function(a) c(locate("gene", a), locate("exon", a)))),
        grep("ALL\\.ID", locate("jxn"), value = TRUE),
        grep("recount_project", locate("metadata"), value = TRUE)
    )
}

## Check them on every non-SRA project and 50 random SRA projects
set.seed(20261216)
check <- c(which(proj$file_source != "sra"), sample(which(proj$file_source == "sra"), 50))
for (i in check) {
    stopifnot(identical(unname(build_urls(proj[i, ])), recount3_urls(proj[i, ])))
}
message("URLs checked against recount3::locate_url() on ", length(check), " projects")

write.table(
    proj,
    file.path(dir_out, "projects.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
