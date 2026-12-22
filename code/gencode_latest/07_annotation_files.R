## gencode_latest_counts_plan.md, steps 1.3 and 1.4, for one annotation (see
## 07_annotation_files.sh):
## * checks the BED file of 06_make_beds.sh: the segments of each gene must
##   cover the union of its exons once
## * for v26 and M23: rebuilds the G026 and M023 GTF files of recount3 and
##   compares them with the published ones
## * for v50 and M25: writes the G050 and M025 GTF files, with the genes and
##   exons of the primary assembly, and compares them with v26 and M23
##
## create_rse() needs the rows of the count files in the order of these GTF
## files, so the order here is also the order of the count files.
##
## Usage: Rscript 07_annotation_files.R <annotation>

library("data.table")
setDTthreads(4)

a <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_in <- file.path(main, "processed-data/gencode_latest/05_get_annotations")
dir_bed <- file.path(main, "processed-data/gencode_latest/06_make_beds")
dir_out <- file.path(main, "processed-data/gencode_latest/07_annotation_files")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

gtf_cols <- c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr")
attr_value <- function(x, key) {
    res <- sub(paste0('^(.*[; ])?', key, ' "?([^";]+)"?;.*$'), "\\2", x)
    res[res == x] <- NA
    res
}
read_gtf <- function(f, types) {
    x <- fread(
        cmd = sprintf("zcat '%s' | grep -v '^#'", f),
        sep = "\t", header = FALSE, quote = "", col.names = gtf_cols,
        colClasses = list(character = c(1:3, 6:9))
    )
    x[type %in% types]
}
gtf_header <- function(f) system(sprintf("zcat '%s' | head -20 | grep '^#'", f), intern = TRUE)

## the union of the exons of each gene, as one string and its length
gene_union <- function(ex) {
    x <- unique(ex[, .(gene_id, chr, strand, start, end)])
    setorder(x, gene_id, chr, start, end)
    x[, prev := shift(cummax(end), fill = -1L), by = .(gene_id, chr)]
    x[, block := cumsum(start > prev + 1L), by = .(gene_id, chr)]
    x <- x[, .(start = min(start), end = max(end)), by = .(gene_id, chr, strand, block)]
    x[, .(
        bp_length = sum(end - start + 1L),
        exons = paste0(chr[1], strand[1], ":", paste(start, end, sep = "-", collapse = ","))
    ), by = gene_id]
}
add_ids <- function(x) {
    x[, gene_id := attr_value(attr, "gene_id")]
    x[, gene_type := attr_value(attr, "gene_type")]
    if (any(x$type == "exon")) {
        x[type == "exon", exon_id := attr_value(attr, "exon_id")]
    }
    stopifnot(!anyNA(x$gene_id), !anyNA(x[type == "exon"]$exon_id))
    x
}
load_annotation <- function(a) {
    f <- file.path(dir_in, "gencode", paste0(a, ".annotation.gtf.gz"))
    x <- add_ids(read_gtf(f, c("gene", "transcript", "exon")))
    un <- gene_union(x[type == "exon"])
    list(file = f, gtf = x, union = un)
}

message(Sys.time(), " reading ", a)
ann <- load_annotation(a)
g <- ann$gtf[type == "gene"]
ex <- ann$gtf[type == "exon"]
g[ann$union, bp_length := i.bp_length, on = "gene_id"]
stopifnot(!anyDuplicated(g$gene_id), !anyNA(g$bp_length))

## BED file: segments of each gene
bed <- fread(file.path(dir_bed, paste0(a, ".bed")),
    header = FALSE, sep = "\t", quote = "",
    col.names = c("chr", "start", "end", "name", "score", "strand")
)
bed[, c("gene_id", "exon_id", "tag") := tstrsplit(name, "|", fixed = TRUE)]
seg <- bed[!is.na(tag), .(bed_length = sum(end - start)), by = gene_id]
g[seg, bed_length := i.bed_length, on = "gene_id"]
bad <- g[is.na(bed_length) | bed_length != bp_length]
shared <- unique(ex[, .(exon_id, gene_id)])[, .N, by = exon_id][N > 1, .N]
main_chr <- "^chr([0-9]+|[XYM])$"
summ <- data.table(
    annotation = a,
    genes = nrow(g),
    genes_not_on_chromosomes = g[!grepl(main_chr, chr), .N],
    transcripts = ann$gtf[type == "transcript", .N],
    exon_rows = nrow(ex),
    unique_exons = uniqueN(ex, by = c("chr", "start", "end", "strand")),
    bed_rows = nrow(bed),
    unique_bed_intervals = uniqueN(bed, by = c("chr", "start", "end")),
    exon_ids_in_2_or_more_genes = shared,
    genes_with_wrong_bed_length = nrow(bad)
)
print(t(summ))
if (nrow(bad)) print(head(bad[, .(chr, start, end, gene_id, bp_length, bed_length)], 10))
fwrite(summ, file.path(dir_out, paste0("summary.", a, ".tsv")), sep = "\t")
fwrite(g[, .(annotation = a, genes = .N, bp = sum(bp_length)), by = gene_type][order(-genes)],
    file.path(dir_out, paste0("gene_types.", a, ".tsv")), sep = "\t")

## recount3 GTF rows
recount3_gene <- function(g) {
    copy(g)[, score := as.character(bp_length)][, ..gtf_cols]
}
recount3_exon <- function(ex) {
    copy(ex)[, `:=`(
        score = as.character(end - start + 1L),
        attr = sprintf('%s recount_exon_id "%s|%d|%d|%s";', attr, chr, start, end, strand)
    )][, ..gtf_cols]
}
as_lines <- function(x) do.call(paste, c(as.list(x), sep = "\t"))

if (grepl("v26|vM23", a)) {
    org <- if (grepl("vM", a)) "mouse" else "human"
    id <- if (org == "mouse") "M023" else "G026"
    pub_g <- read_gtf(file.path(dir_in, "recount3", sprintf("%s.gene_sums.%s.gtf.gz", org, id)), "gene")
    pub_e <- read_gtf(file.path(dir_in, "recount3", sprintf("%s.exon_sums.%s.gtf.gz", org, id)), "exon")
    new_g <- recount3_gene(g)
    new_e <- recount3_exon(ex)
    if (org == "mouse") {
        ## M023 has no exon lengths, and its exon_id is the first attribute
        new_e[, score := "."]
        flat <- function(x) vapply(strsplit(x, "; *"), function(y) paste(sort(y), collapse = "; "), "")
        pub_e[, attr := flat(attr)]
        new_e[, attr := flat(attr)]
    }
    res <- data.table(
        annotation = id,
        type = c("gene", "exon"),
        published_rows = c(nrow(pub_g), nrow(pub_e)),
        rebuilt_rows = c(nrow(new_g), nrow(new_e)),
        same_rows = c(
            sum(sort(as_lines(pub_g), method = "radix") == sort(as_lines(new_g), method = "radix")),
            sum(sort(as_lines(pub_e), method = "radix") == sort(as_lines(new_e), method = "radix"))
        ),
        same_bp_length = c(sum(pub_g[, .(gene_id = attr_value(attr, "gene_id"), score)][g, on = "gene_id"]$score == g$bp_length), NA)
    )
    print(res)
    fwrite(res, file.path(dir_out, paste0("rebuilt_vs_published.", id, ".tsv")), sep = "\t")
}

if (grepl("v50.primary|vM25", a)) {
    org <- if (grepl("vM", a)) "mouse" else "human"
    id <- if (org == "mouse") "M025" else "G050"
    old <- if (org == "mouse") "gencode.vM23.primary_assembly" else "gencode.v26.chr_patch_hapl_scaff"
    sizes <- fread(file.path(main, if (org == "mouse") {
        "processed-data/mouse/01_setup/02_get_unify_refs/grcm38_unify"
    } else {
        "processed-data/human/07_realign/00_get_unify_refs/hg38_unify"
    }, "recount_pump.chr_sizes.tsv"), header = FALSE)[[1]]
    ## The scaffolds of the hg38 genome that we aligned to have UCSC names:
    ## KI270728.1 of GENCODE is chr16_KI270728v1_random there
    rename_chr <- function(x) {
        u <- unique(x)
        new <- vapply(u, function(k) {
            if (k %in% sizes) return(k)
            hit <- grep(paste0("_", sub(".", "v", k, fixed = TRUE), "(_random)?$"), sizes, value = TRUE)
            if (length(hit) == 1) hit else NA_character_
        }, "")
        if (anyNA(new)) stop("Not in the genome: ", paste(u[is.na(new)], collapse = " "))
        message(sum(u != new), " of ", length(u), " sequences renamed")
        unname(new[x])
    }
    for (x in list(g, ex)) set(x, j = "chr", value = rename_chr(x$chr))
    setorder(g, chr, start, end, gene_id)
    setorder(ex, chr, start, end, gene_id, na.last = TRUE)
    for (type in c("gene", "exon")) {
        d <- file.path(dir_out, "release", org, "annotations", paste0(type, "_sums"))
        dir.create(d, showWarnings = FALSE, recursive = TRUE)
        f <- file.path(d, sprintf("%s.%s_sums.%s.gtf", org, type, id))
        writeLines(gtf_header(ann$file), f)
        fwrite(if (type == "gene") recount3_gene(g) else recount3_exon(ex), f,
            append = TRUE, sep = "\t", quote = FALSE, col.names = FALSE)
        system2("gzip", c("-f", shQuote(f)))
        message(f, ".gz: ", file.size(paste0(f, ".gz")), " bytes")
    }

    ## Compare with the current annotation, by gene id without its version
    message(Sys.time(), " reading ", old)
    o <- load_annotation(old)
    no_version <- function(x) sub("\\.[0-9]+", "", x)
    og <- merge(o$gtf[type == "gene", .(gene_id, chr, gene_type)], o$union, by = "gene_id")
    ng <- merge(ann$gtf[type == "gene", .(gene_id, chr, gene_type)], ann$union, by = "gene_id")
    ## Genes on patches and haplotypes are not in the genome
    og <- og[grepl(main_chr, chr) | org == "mouse"]
    og[, id := no_version(gene_id)]
    ng[, id := no_version(gene_id)]
    stopifnot(!anyDuplicated(og$id), !anyDuplicated(ng$id))
    m <- merge(og, ng, by = "id", all = TRUE, suffixes = c(".old", ".new"))
    m[, status := fcase(
        is.na(gene_id.old), "new gene",
        is.na(gene_id.new), "gene id not in the new annotation",
        exons.old == exons.new, "same exons",
        default = "different exons"
    )]
    tab <- m[, .(genes = .N), by = .(
        gene_type = fcoalesce(gene_type.new, gene_type.old), status
    )]
    tab <- rbind(m[, .(gene_type = "all", genes = .N), by = status][, .(gene_type, status, genes)], tab)
    tab[, annotation := id]
    print(tab[gene_type %in% c("all", "protein_coding", "lncRNA")])
    fwrite(tab, file.path(dir_out, sprintf("old_vs_new.%s.tsv", id)), sep = "\t")
    fwrite(m[status == "same exons", .(gene_id.old, gene_id.new, bp_length.new)],
        file.path(dir_out, sprintf("same_exons.%s.tsv.gz", id)), sep = "\t")
}
message(Sys.time(), " done")
print(sessionInfo())
