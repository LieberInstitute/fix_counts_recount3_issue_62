## Loads projects of the release folder with recount3, as users will after the upload:
## one of each type of change. The files that are not in the release (metadata and
## annotations) are the public ones.
##
## Checks:
## * the samples are all those of the metadata, and no counts are missing
## * the exons (gene files: the genes) that are in the old and new annotation, with the
##   same coordinates (all the same exons), have the same counts in both files. The
##   corrected files of the old annotations were made from the exon sums of each sample
##   of 2020, and those of the new ones from the BigWig files
## * the junction totals of each sample are those of its recount_qc
##
## Usage: sbatch 07_test_release.sh
## Writes processed-data/release/07_test_release/results.<task>.tsv

## recount3 1.24.22, from its RELEASE_3_24 branch, installed in this folder: conda_R/4.6
## has 1.22.0, which fails for projects with samples that are not in the junction files
.libPaths(c("../../processed-data/release/07_test_release/tmp/lib", .libPaths()))
library("recount3")
library("SummarizedExperiment")
stopifnot(packageVersion("recount3") >= "1.24.22")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_out <- file.path(main, "processed-data/release/07_test_release")
files <- file.path(main, "release/files")
s3 <- "https://recount-opendata.s3.amazonaws.com/recount3/release"
bsp <- file.path(main, "processed-data/human/02_junctions/04_bsp2/published")

tests <- read.table(header = TRUE, text = "
organism source project types
mouse sra SRP126833 gene,exon,jxn
mouse sra SRP170963 gene,exon,jxn
mouse sra SRP048898 gene,exon
human sra SRP126664 exon
human sra SRP079879 exon
human sra SRP076277 gene
human sra SRP133209 jxn
human LIBD BSP2_HIPPO jxn
human LIBD DGGCL gene,exon,jxn
mouse sra SRP117703 jxn
")
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(task %in% seq_len(nrow(tests)))
o <- tests$organism[task]
s <- tests$source[task]
p <- tests$project[task]
types <- strsplit(tests$types[task], ",")[[1]]
home <- paste0("data_sources/", s)
old_id <- c(human = "G026", mouse = "M023")[[o]]
new_id <- c(human = "G050", mouse = "M025")[[o]]
annotation <- c(human = "gencode_v26", mouse = "gencode_v23")[[o]]
root <- file.path(dir_out, "tmp", p)

## A folder with links to the files of the release, or the public files
get <- function(path) {
    to <- file.path(root, path)
    dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
    if (file.exists(to)) {
        return(invisible(to))
    }
    local <- c(
        file.path(files, path), file.path(dir_d, "05_get_annotations/recount3", basename(path)),
        list.files(bsp, paste0("^", basename(path), "$"), recursive = TRUE, full.names = TRUE)
    )
    local <- local[file.exists(local)]
    if (length(local) > 0) {
        message(if (startsWith(local[1], files)) "release: " else "published copy: ", path)
        stopifnot(file.symlink(local[1], to))
    } else {
        message("public: ", path)
        utils::download.file(file.path(s3, path), to, quiet = TRUE, mode = "wb")
    }
}
rel <- function(u) substring(u, nchar(root) + 2)
get(file.path(o, "homes_index"))
## In a local folder, recount3 finds the sources by the names of these folders
dir.create(file.path(root, o, "data_sources", s), showWarnings = FALSE, recursive = TRUE)
urls <- locate_url(p, home, type = "metadata", organism = o, recount3_url = root)
for (u in rel(urls)) try(get(u), silent = TRUE)
md_files <- file_retrieve(urls, verbose = FALSE)
qc <- read_metadata(md_files)

## Blocks of each gene, to find the genes with the same exons in both annotations
gene_blocks <- function(set, id) {
    bed <- data.table::fread(file.path(dir_d, "14_count_maps", paste0(set, ".bed")))
    m <- readRDS(file.path(dir_d, "14_count_maps", paste0(set, ".rds")))[[id]]
    gene <- rep(seq_along(m$gene_ids), diff(c(0, m$gene_last_block)))
    x <- paste(bed$V1[m$block$first], bed$V2[m$block$first], bed$V3[m$block$last])
    setNames(vapply(split(x, gene), paste, "", collapse = ";"), m$gene_ids)
}

res <- do.call(rbind, lapply(types, function(type) {
    if (type == "jxn") {
        urls <- locate_url(p, home, type = "jxn", organism = o, recount3_url = root)
        for (u in rel(urls)) get(u)
    } else {
        urls <- locate_url(p, home, type = type, organism = o, annotation = annotation, recount3_url = root)
        url_ann <- locate_url_ann(type, o, annotation, recount3_url = root)
        for (u in rel(c(urls, url_ann))) get(u)
    }
    rse <- create_rse_manual(p, home, type = type, organism = o, annotation = annotation, recount3_url = root, verbose = FALSE)
    x <- if (type == "jxn") assay(rse, "counts") else assay(rse, "raw_counts")
    r <- data.frame(
        organism = o, source = s, project = p, type = type, rows = nrow(rse), samples = ncol(rse),
        metadata_samples = nrow(qc), na = sum(is.na(x)), zero_samples = sum(Matrix::colSums(x) == 0),
        dropped_by_metadata = NA, compared = NA, differ = NA, max_difference = NA
    )
    stopifnot(setequal(colnames(rse), qc$external_id))
    if (type == "jxn") {
        n <- as.numeric(rse$recount_qc.junction_count)
        cov <- as.numeric(rse$recount_qc.junction_coverage)
        r$compared <- ncol(x)
        r$differ <- sum(Matrix::colSums(x > 0) != n | Matrix::colSums(x) != cov)
    } else {
        f_new <- file.path(files, o, home, paste0(type, "_sums"), substring(p, nchar(p) - 1), p, sprintf("%s.%s_sums.%s.%s.gz", s, type, p, new_id))
        y <- read_counts(f_new)
        ## recount3 only keeps the samples that are in all the metadata files: some
        ## are not in the public recount_pred file (08_metadata_rows.sh)
        stopifnot(all(colnames(x) %in% colnames(y)))
        r$dropped_by_metadata <- ncol(y) - ncol(x)
        if (type == "gene") {
            a <- gene_blocks(paste0("old_", o), old_id)
            b <- gene_blocks(paste0("new_", o), new_id)
            stopifnot(all(names(b) %in% rownames(y)))
            i <- names(a)[a %in% b]
            j <- names(b)[match(a[i], b)]
        } else {
            i <- intersect(rowRanges(rse)$recount_exon_id, rownames(y))
            j <- i
        }
        u <- as.matrix(x)[if (type == "gene") i else match(i, rowRanges(rse)$recount_exon_id), , drop = FALSE]
        v <- as.matrix(y[j, colnames(x), drop = FALSE])
        d <- abs(u - v)
        r$compared <- length(i)
        r$differ <- sum(rowSums(d) > 0)
        r$max_difference <- max(d)
        if (any(d > 0)) print(head(cbind(id = i, max = apply(d, 1, max))[rowSums(d) > 0, , drop = FALSE], 10))
    }
    print(r)
    r
}))
write.table(res, file.path(dir_out, paste0("results.", task, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
if (task == 1) {
    ## The number of samples of each project
    get("mouse/data_sources/sra/metadata/sra.recount_project.MD.gz")
    a <- available_projects("mouse", recount3_url = root, available_homes = "data_sources/sra")
    want <- c(SRP170963 = 369, SRP126833 = 530, SRP150473 = 28650)
    print(a[match(names(want), a$project), ])
    stopifnot(all(a$n_samples[match(names(want), a$project)] == want), sum(a$n_samples) == 417948)
}
library("sessioninfo")
options(width = 120)
session_info()
