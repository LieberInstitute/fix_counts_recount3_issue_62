## Loads the new annotations (GENCODE v50, RefSeq R202611 and GENCODE M25) from the release
## folder with the version of recount3 that has them (1.25.26 or later in devel, 1.24.23
## in RELEASE_3_24), as users will after the upload. The metadata files that are not in the
## release are the public ones.
##
## Checks:
## * create_rse_manual() has all the samples of recount_qc, or drops with a warning those
##   that are not in release/samples_without_new_counts.tsv.gz
## * a project without any sample in the new annotations gives a clear error
## * transform_counts() gives finite counts to all the samples with reads
## * the samples that are not in recount_pred are kept
##
## Usage: sbatch 11_test_package.sh
## Writes processed-data/release/11_test_package/results.<task>.tsv

.libPaths(c("../../processed-data/release/07_test_release/tmp/lib_devel", .libPaths()))
library("recount3")
library("SummarizedExperiment")
stopifnot(packageVersion("recount3") >= "1.25.26")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_out <- file.path(main, "processed-data/release/11_test_package")
dir.create(dir_out, showWarnings = FALSE)
files <- file.path(main, "release/files")
s3 <- "https://recount-opendata.s3.amazonaws.com/recount3/release"
tests <- read.table(header = TRUE, text = "
organism source project
mouse sra SRP170963
human sra SRP133209
human gtex BLADDER
human tcga CHOL
human LIBD DGGCL
human ANSWER_ALS ANSWER_ALS_V5
human ANSWER_ALS ANSWER_ALS
human sra SRP103118
human sra SRP009615
")
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
o <- tests$organism[task]
s <- tests$source[task]
p <- tests$project[task]
home <- paste0("data_sources/", s)
root <- file.path(main, "processed-data/release/07_test_release/tmp", paste0("package.", p))
annotations <- list(human = c("gencode_v50", "refseq_r202611"), mouse = "gencode_v25")[[o]]
stopifnot(all(annotations %in% annotation_options(o)))
rel <- function(u) substring(u, nchar(root) + 2)
get <- function(path) {
    to <- file.path(root, path)
    dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
    if (file.exists(to)) return(invisible())
    local <- file.path(files, path)
    if (file.exists(local)) {
        stopifnot(file.symlink(local, to))
    } else if (grepl("/metadata/|homes_index", path)) {
        ## Not every project has recount_pred and recount_seq_qc
        if (httr::status_code(httr::HEAD(file.path(s3, path))) == 200) {
            utils::download.file(file.path(s3, path), to, quiet = TRUE, mode = "wb")
        }
    }
}
get(file.path(o, "homes_index"))
dir.create(file.path(root, o, "data_sources", s), showWarnings = FALSE, recursive = TRUE)
urls <- locate_url(p, home, type = "metadata", organism = o, recount3_url = root)
for (u in rel(urls)) get(u)
qc <- read.delim(file.path(root, rel(grep("recount_qc", urls, value = TRUE))), check.names = FALSE)
without <- read.delim(gzfile(file.path(main, "release/samples_without_new_counts.tsv.gz")))
without <- without$external_id[without$project == p]

res <- do.call(rbind, lapply(annotations, function(a) do.call(rbind, lapply(c("gene", "exon"), function(type) {
    urls <- locate_url(p, home, type = type, organism = o, annotation = a, recount3_url = root)
    for (u in rel(c(urls, locate_url_ann(type, o, a, recount3_url = root)))) get(u)
    msg <- character()
    rse <- withCallingHandlers(
        tryCatch(
            create_rse_manual(p, home, type = type, organism = o, annotation = a, recount3_url = root, verbose = FALSE),
            error = function(e) {
                msg <<- c(msg, paste("error:", conditionMessage(e)))
                NULL
            }
        ),
        warning = function(w) {
            msg <<- c(msg, paste("warning:", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }
    )
    cat(msg, sep = "\n")
    expected <- setdiff(qc$external_id, without)
    if (length(expected) == 0) {
        stopifnot(is.null(rse), any(grepl("There are no .* counts|None of the samples", msg)))
        return(data.frame(project = p, annotation = a, type, rows = 0, samples = 0, qc_samples = nrow(qc), dropped = nrow(qc), not_in_pred = NA, result = "error, as expected"))
    }
    stopifnot(setequal(colnames(rse), expected), any(grepl("Dropping", msg)) == (length(without) > 0))
    x <- transform_counts(rse)
    has <- colSums(assay(rse, "raw_counts")) > 0
    stopifnot(all(is.finite(x[, has])))
    info <- S4Vectors::metadata(rse)$annotation_info
    stopifnot(info$annotation == a, nrow(info) == 1)
    data.frame(project = p, annotation = a, type, rows = nrow(rse), samples = ncol(rse), qc_samples = nrow(qc), dropped = nrow(qc) - ncol(rse), not_in_pred = sum(is.na(rse$recount_pred.pattern.predict.type %||% rep(0, ncol(rse)))), result = "right")
}))))
print(res)
## 8 of the 33 samples of this project are not in recount_pred
if (p == "SRP103118") stopifnot(all(res$samples == 33), all(res$not_in_pred == 8))
write.table(res, file.path(dir_out, paste0("results.", task, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
sessioninfo::session_info()
