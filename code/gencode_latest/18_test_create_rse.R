## gencode_latest_counts_plan.md, step 2.4: loads the new counts of some pilot
## projects with recount3::create_rse(), from a local folder with the layout of
## the recount3 files (see 18_test_create_rse.sh).
##
## recount3 does not know the new annotations yet, so this adds them to 2 of its
## functions, as the package update would do.
##
## Also checks that genes with the same exons in the old and new annotation have
## the same counts. Writes processed-data/gencode_latest/18_test_create_rse/results.tsv

library("recount3")
library("SummarizedExperiment")

main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_out <- file.path(dir_d, "18_test_create_rse")
release <- file.path(dir_out, "release")
s3 <- "https://recount-opendata.s3.amazonaws.com/recount3/release"

new_options <- list(human = c("gencode_v50", "refseq_202611"), mouse = "gencode_v25")
new_ext <- c(gencode_v50 = "G050", refseq_202611 = "R202611", gencode_v25 = "M025")
old_options <- recount3::annotation_options
old_ext <- recount3::annotation_ext
replace_fun <- function(name, f) {
    environment(f) <- list2env(list(old_options = old_options, old_ext = old_ext, new_options = new_options, new_ext = new_ext), parent = asNamespace("recount3"))
    assignInNamespace(name, f, "recount3")
}
replace_fun("annotation_options", function(organism = c("human", "mouse")) {
    organism <- match.arg(organism)
    c(old_options(organism), new_options[[organism]])
})
replace_fun("annotation_ext", function(organism = c("human", "mouse"), annotation = annotation_options(organism)) {
    organism <- match.arg(organism)
    annotation <- match.arg(annotation)
    if (annotation %in% names(new_ext)) new_ext[[annotation]] else old_ext(organism, annotation)
})

tests <- read.table(header = TRUE, text = "
organism source project
human sra SRP149665
human sra ERP125124
human gtex BLADDER
human tcga CHOL
mouse sra SRP017611
mouse sra SRP237439
")
link <- function(from, to) {
    dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
    if (!file.exists(to)) stopifnot(file.symlink(from, to))
}
fetch <- function(path) {
    to <- file.path(release, path)
    if (!file.exists(to)) {
        dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
        utils::download.file(file.path(s3, path), to, quiet = TRUE, mode = "wb")
    }
}
for (o in c("human", "mouse")) {
    for (type in c("gene_sums", "exon_sums")) {
        link(file.path(dir_d, "13_unique_exons/release", o, "annotations", type), file.path(release, o, "annotations", type))
        for (s in unique(tests$source[tests$organism == o])) {
            link(file.path(dir_d, "16_count_projects/new", o, "data_sources", s, type), file.path(release, o, "data_sources", s, type))
        }
    }
    fetch(file.path(o, "homes_index"))
}

## Blocks of each gene, to find the genes with the same exons in 2 annotations
gene_blocks <- function(set, id) {
    bed <- data.table::fread(file.path(dir_d, "14_count_maps", paste0(set, ".bed")))
    m <- readRDS(file.path(dir_d, "14_count_maps", paste0(set, ".rds")))[[id]]
    gene <- rep(seq_along(m$gene_ids), diff(c(0, m$gene_last_block)))
    x <- paste(bed$V1[m$block$first], bed$V2[m$block$first], bed$V3[m$block$last])
    setNames(vapply(split(x, gene), paste, "", collapse = ";"), m$gene_ids)
}
old_id <- c(human = "G026", mouse = "M023")
main_id <- c(human = "G050", mouse = "M025")
blocks <- lapply(c(human = "human", mouse = "mouse"), function(o) {
    list(old = gene_blocks(paste0("old_", o), old_id[[o]]), new = gene_blocks(paste0("new_", o), main_id[[o]]))
})

res <- do.call(rbind, lapply(seq_len(nrow(tests)), function(i) {
    o <- tests$organism[i]
    s <- tests$source[i]
    p <- tests$project[i]
    home <- paste0("data_sources/", s)
    urls <- locate_url(p, home, type = "metadata", organism = o, recount3_url = release)
    for (u in substring(urls, nchar(release) + 2)) try(fetch(u), silent = TRUE)
    do.call(rbind, lapply(new_options[[o]], function(a) {
        do.call(rbind, lapply(c("gene", "exon"), function(type) {
            rse <- create_rse_manual(p, home, type = type, organism = o, annotation = a, recount3_url = release, verbose = FALSE)
            x <- assay(rse, "raw_counts")
            r <- data.frame(
                organism = o, source = s, project = p, annotation = a, type = type, rows = nrow(rse), samples = ncol(rse),
                zero_samples = sum(colSums(x) == 0), na = sum(is.na(x)),
                transform_ok = tryCatch(all(is.finite(transform_counts(rse))), error = function(e) conditionMessage(e)),
                same_exon_genes = NA, same_counts = NA
            )
            if (type == "gene" && new_ext[[a]] == main_id[[o]]) {
                lo <- substring(p, nchar(p) - 1)
                old <- recount3::read_counts(file.path(
                    dir_d, "16_count_projects/old", o, "data_sources", s, "gene_sums", lo, p,
                    sprintf("%s.gene_sums.%s.%s.gz", s, p, old_id[[o]])
                ))
                b <- blocks[[o]]
                m <- match(b$new, b$old)
                k <- which(!is.na(m))
                r$same_exon_genes <- length(k)
                r$same_counts <- sum(rowSums(x[k, , drop = FALSE] != old[m[k], colnames(x), drop = FALSE]) == 0)
            }
            print(r)
            r
        }))
    }))
}))
write.table(res, file.path(dir_out, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

library("sessioninfo")
options(width = 120)
session_info()
