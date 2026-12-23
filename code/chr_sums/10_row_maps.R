## Which disjoint exons make each row of the published files, for remake.c.
##
## Usage: Rscript 10_row_maps.R <human or mouse>
## Writes, in processed-data/chr_sums/10_row_maps (not in git):
## * <organism>.pieces.tsv: the rows of the per-run files, and their position when
##   sorted by chromosome, strand and start
## * <organism>.<type>.<annotation>.tsv: for each row of the published files: id,
##   chromosome, number of ranges, and the first and last disjoint exon of each one
##
## The exons are the ones of the ids of the published files. The mouse genes are
## those of the file that the unifier used, as the new files of the other mouse
## projects, with the known error of ENSMUSG00000074994.5 (see 00_rows.R).

library("data.table")
setDTthreads(4)
org <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_out <- file.path(main, "processed-data/chr_sums/10_row_maps")
dir.create(dir_out, showWarnings = FALSE)
refs <- file.path(main, "raw-data/recount3/monorail-external", c(human = "hg38_unify", mouse = "grcm38_unify")[[org]])
save <- function(x, name) fwrite(x, file.path(dir_out, paste0(org, ".", name, ".tsv")), sep = "\t", col.names = FALSE, quote = FALSE)
ids <- function(f) fread(cmd = sprintf("zcat '%s' | tail -n +4 | cut -f 1", f), header = FALSE, sep = "\t")$V1

pieces <- fread(cmd = sprintf("zcat '%s' | tail -n +2 | cut -f 1-3,6", file.path(refs, "exons.w_header.bed.gz")), col.names = c("chr", "start", "end", "strand"))
pieces[, row := .I]
setorder(pieces, chr, strand, start)
stopifnot(pieces[, all(start >= shift(end, fill = 0L)), by = .(chr, strand)]$V1)
pieces[, k := .I - 1L]
save(pieces[order(row), .(paste(chr, start, end, sep = "|"), k)], "pieces")
len <- c(0, cumsum(as.numeric(pieces$end - pieces$start)))

exon_map <- function(f, annotation) {
    id <- ids(f)
    ex <- as.data.table(tstrsplit(id, "|", fixed = TRUE, type.convert = FALSE))
    setnames(ex, c("chr", "start", "end", "strand"))
    ex[, `:=`(start = as.integer(start) - 1L, end = as.integer(end))]
    first <- pieces[ex, on = .(chr, strand, start), k]
    last <- pieces[ex, on = .(chr, strand, end), k]
    stopifnot(!anyNA(first), !anyNA(last), all(len[last + 2] - len[first + 1] == ex$end - ex$start))
    save(data.table(id, ex$chr, 1L, first, last), paste0("exon.", annotation))
    message(annotation, ": ", length(id), " exons")
}
if (org == "human") {
    for (a in c("G026", "G029", "F006", "R109", "ERCC", "SIRV")) {
        exon_map(file.path(main, "processed-data/human/05_fix_exons/published/44/SRP101844", paste0("sra.exon_sums.SRP101844.", a, ".gz")), a)
    }
} else {
    pub <- file.path(main, "processed-data/gencode_latest/17_compare_published/published/mouse")
    exon_map(file.path(pub, "sra.exon_sums.SRP002888.M023.gz"), "M023")
    gid <- ids(file.path(pub, "sra.gene_sums.SRP002888.M023.gz"))
    d <- fread(file.path(refs, "disjoint2exons2genes.bed"), header = FALSE, sep = "\t", select = c(1:3, 6, 10), col.names = c("chr", "start", "end", "strand", "id"))
    d <- unique(d[id %in% gid])
    d <- rbind(d, data.table(chr = "chr2", start = 104794503L, end = 104794657L, strand = "-", id = "ENSMUSG00000074994.5"))
    stopifnot(!anyDuplicated(d), setequal(d$id, gid))
    d[pieces, on = .(chr, start, end, strand), k := i.k]
    stopifnot(!anyNA(d$k))
    setorder(d, id, k)
    d[, range := cumsum(k != shift(k, fill = -2L) + 1L), by = id]
    d <- d[, .(first = min(k), last = max(k)), by = .(id, chr, range)]
    d <- d[, .(n = .N, ranges = paste(first, last, sep = "\t", collapse = "\t")), by = .(id, chr)]
    stopifnot(!anyDuplicated(d$id))
    save(d[match(gid, id)], "gene.M023")
    message("M023: ", length(gid), " genes")
}
