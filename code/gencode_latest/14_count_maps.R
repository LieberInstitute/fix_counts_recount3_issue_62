## gencode_latest_counts_plan.md, phase 2: what 16_count_project.R needs to
## count a set of annotations (see 14_count_maps.sh). The sets are:
## * new_human: G050 and R202611; new_mouse: M025 (GTF files of
##   13_unique_exons.sh)
## * old_human: G026; old_mouse: M023 (the published GTF files), to check the
##   method against the published counts
##
## Only uses the recount3 GTF files, so the rows of the counts have the same ids
## and order. Writes, in processed-data/gencode_latest/14_count_maps:
## * <set>.bed: the disjoint exons
## * <set>.rds: for each annotation, the ids of its exons and genes, and the
##   first and last disjoint exon of each exon and block of a gene's exon union
##
## Usage: Rscript 14_count_maps.R <set>

library("data.table")
setDTthreads(4)

set_name <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_out <- file.path(dir_d, "14_count_maps")
dir.create(dir_out, showWarnings = FALSE)
org <- sub(".*_", "", set_name)
ids <- list(new_human = c("G050", "R202611"), new_mouse = "M025", old_human = "G026", old_mouse = "M023")[[set_name]]
gtf_file <- function(id, type) {
    f <- sprintf("%s.%s_sums.%s.gtf.gz", org, type, id)
    if (startsWith(set_name, "old")) {
        file.path(dir_d, "05_get_annotations/recount3", f)
    } else {
        file.path(dir_d, "13_unique_exons/release", org, "annotations", paste0(type, "_sums"), f)
    }
}
read_gtf <- function(f) {
    x <- fread(
        cmd = sprintf("zcat '%s' | grep -v '^#' | cut -f 1,4-7,9", f), sep = "\t",
        header = FALSE, quote = "", colClasses = list(character = c(1, 4:6)),
        col.names = c("chr", "start", "end", "score", "strand", "attr")
    )
    x[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
    x[]
}
annotations <- lapply(setNames(ids, ids), function(id) {
    g <- read_gtf(gtf_file(id, "gene"))
    ex <- read_gtf(gtf_file(id, "exon"))
    ex[, id := sub('.*recount_exon_id "([^"]+)".*', "\\1", attr)]
    stopifnot(all(ex$id == ex[, paste(chr, start, end, strand, sep = "|")]), !anyDuplicated(g$gene_id))
    ## exons of 2 or more genes have their ids separated by commas
    ge <- unique(ex[, .(chr, start, end, gene_id)])
    n <- lengths(strsplit(ge$gene_id, ",", fixed = TRUE))
    ge <- ge[rep(seq_len(.N), n)][, gene_id := unlist(strsplit(ge$gene_id, ",", fixed = TRUE))]
    ge[, row := match(gene_id, g$gene_id)]
    stopifnot(!anyNA(ge$row), uniqueN(ge$row) == nrow(g))
    setorder(ge, row, start, end)
    ge[, prev := shift(cummax(end), fill = -1L), by = row]
    ge[, block := cumsum(start > prev + 1L), by = row]
    blocks <- ge[, .(chr = chr[1], start = min(start), end = max(end)), by = .(row, block)]
    bp <- blocks[, sum(end - start + 1L), by = row]$V1
    message(id, ": ", sum(bp != as.integer(g$score)), " of ", nrow(g), " genes with another bp_length in the GTF file")
    list(gene_ids = g$gene_id, exon_ids = ex$id, exons = ex[, .(chr, start, end)], blocks = blocks)
})

x <- unique(rbindlist(lapply(annotations, `[[`, "exons")))
cuts <- rbind(x[, .(chr, pos = start, d = 1L)], x[, .(chr, pos = end + 1L, d = -1L)])
cuts <- cuts[, .(d = sum(d)), keyby = .(chr, pos)]
cuts[, `:=`(depth = cumsum(d), end = shift(pos, type = "lead") - 1L), by = chr]
pieces <- cuts[depth > 0, .(chr, start = pos, end)]
pieces[, i := .I]
bed <- file.path(dir_out, paste0(set_name, ".bed"))
fwrite(pieces[, .(chr, start - 1L, end)], bed, sep = "\t", col.names = FALSE)
map_pieces <- function(r) {
    first <- pieces[r, on = .(chr, start), i]
    last <- pieces[r, on = .(chr, end), i]
    len <- c(0, cumsum(as.numeric(pieces$end - pieces$start + 1L)))
    stopifnot(!anyNA(first), !anyNA(last), all(len[last + 1] - len[first] == r$end - r$start + 1L))
    list(first = first, last = last)
}
res <- lapply(annotations, function(a) {
    b <- map_pieces(a$blocks)
    list(
        gene_ids = a$gene_ids, exon_ids = a$exon_ids, exon = map_pieces(a$exons),
        ## blocks are sorted by gene, so gene sums are differences of their cumulative sums
        block = b, gene_last_block = cumsum(tabulate(a$blocks$row, length(a$gene_ids)))
    )
})
saveRDS(res, file.path(dir_out, paste0(set_name, ".rds")))

## The maps of new annotations must be those of 13_unique_exons.R
if (startsWith(set_name, "new")) {
    d13 <- file.path(dir_d, "13_unique_exons")
    stopifnot(unname(tools::md5sum(bed)) == unname(tools::md5sum(file.path(d13, paste0(org, ".disjoint.bed")))))
    for (id in ids) {
        em <- fread(file.path(d13, paste0(id, ".exon_map.tsv.gz")))
        gm <- fread(file.path(d13, paste0(id, ".gene_map.tsv.gz")))
        stopifnot(
            all(em$first == res[[id]]$exon$first), all(em$last == res[[id]]$exon$last),
            all(gm$first == res[[id]]$block$first), all(gm$last == res[[id]]$block$last)
        )
    }
    message("Same disjoint exons and maps as 13_unique_exons.R")
}
message(set_name, ": ", nrow(pieces), " disjoint exons")
