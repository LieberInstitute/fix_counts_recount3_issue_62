## Rows and weights that chr_sums.c needs for one organism (see README.md).
##
## Usage: Rscript 00_rows.R <human or mouse>
## Writes, in processed-data/chr_sums/00_rows:
## * <organism>.groups.tsv: the groups of rows (chromosomes, ERCC, and the other
##   sequences together)
## * <organism>.gene.tsv and <organism>.exon.tsv: the rows of the published G026
##   or M023 files, in their order: id, group (from 0), and 1 for those of chrY
## * <organism>.pieces.tsv: the rows of the all.exon_bw_count.zst files:
##   chr|start|end, group, and how many of the published exons and genes contain it
## * human.table.tsv and human.table_pieces.tsv: like human.exon.tsv and
##   human.pieces.tsv, for the rows of the 2020 unifier tables, which have the exons
##   of the 6 annotations

library("data.table")
setDTthreads(4)
org <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_out <- file.path(main, "processed-data/chr_sums/00_rows")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
refs <- file.path(main, "raw-data/recount3/monorail-external", c(human = "hg38_unify", mouse = "grcm38_unify")[[org]])
example <- function(type) {
    file.path(
        main, "processed-data/gencode_latest/17_compare_published/published", org,
        sprintf(c(human = "gtex.%s_sums.BLADDER.G026.gz", mouse = "sra.%s_sums.SRP002888.M023.gz")[[org]], type)
    )
}
groups <- c(paste0("chr", c(1:c(human = 22, mouse = 19)[[org]], "X", "Y", "M")), "ERCC", "other")
group <- function(chr) match(ifelse(startsWith(chr, "ERCC"), "ERCC", ifelse(chr %in% groups, chr, "other")), groups) - 1L
fwrite(data.table(group = seq_along(groups) - 1L, name = groups), file.path(dir_out, paste0(org, ".groups.tsv")), sep = "\t")
## Renamed when complete, because jobs may be reading the previous file
save <- function(x, name) {
    f <- file.path(dir_out, paste0(org, ".", name, ".tsv"))
    fwrite(x, paste0(f, ".tmp"), sep = "\t", col.names = FALSE, quote = FALSE)
    file.rename(paste0(f, ".tmp"), f)
}

pieces <- fread(cmd = sprintf("zcat '%s' | tail -n +2 | cut -f 1-3,6", file.path(refs, "exons.w_header.bed.gz")), col.names = c("chr", "start", "end", "strand"))
pieces[, i := .I]
stopifnot(!anyDuplicated(pieces[, .(chr, start, end, strand)]))

## Exons: from their coordinates
id <- fread(cmd = sprintf("zcat '%s' | tail -n +4 | cut -f 1", example("exon")), header = FALSE, sep = "\t")$V1
setorder(pieces, chr, strand, start)
stopifnot(pieces[, all(start >= shift(end, fill = 0L)), by = .(chr, strand)]$V1)
pieces[, k := .I]
len <- c(0, cumsum(as.numeric(pieces$end - pieces$start)))
count_exons <- function(id, name) {
    ex <- as.data.table(tstrsplit(id, "|", fixed = TRUE, type.convert = FALSE))
    setnames(ex, c("chr", "start", "end", "strand"))
    ex[, `:=`(start = as.integer(start) - 1L, end = as.integer(end))]
    save(data.table(id, group(ex$chr), as.integer(ex$chr == "chrY")), name)
    first <- pieces[ex, on = .(chr, strand, start), k]
    last <- pieces[ex, on = .(chr, strand, end), k]
    stopifnot(!anyNA(first), !anyNA(last), all(len[last + 1] - len[first] == ex$end - ex$start))
    cumsum(tabulate(first, nrow(pieces)) - c(0L, tabulate(last, nrow(pieces))[-nrow(pieces)]))
}
pieces[, exons := count_exons(id, "exon")]
if (org == "human") {
    f <- list.files(file.path(main, "processed-data/human/05_fix_exons/01_split_rejoined4"), "RP[0-9]+\\.tsv\\.gz$", full.names = TRUE)
    f <- f[which.min(file.size(f))]
    pieces[, table_exons := count_exons(fread(cmd = sprintf("zcat '%s' | cut -f 1 | tail -n +2", f), header = FALSE, sep = "\t")$V1, "table")]
}

## Genes: from the file that the unifier used, because the published counts of
## at least 1 gene do not follow from the GTF file
gid <- fread(cmd = sprintf("zcat '%s' | tail -n +4 | cut -f 1", example("gene")), header = FALSE, sep = "\t")$V1
d <- fread(file.path(refs, "disjoint2exons2genes.bed"), header = FALSE, sep = "\t", select = c(1:3, 6, 7, 10), col.names = c("chr", "start", "end", "strand", "gene_chr", "id"))
if (org == "human") d <- d[endsWith(id, ".G026")][, id := sub("\\.G026$", "", id)]
missing <- setdiff(gid, d$id)
message(length(gid), " genes, ", length(missing), " not in disjoint2exons2genes.bed: ", paste(head(missing), collapse = " "))
d <- unique(d[id %in% gid])
gene_chr <- unique(d[, .(id, gene_chr)])
stopifnot(!anyDuplicated(gene_chr$id), !length(missing))
chr <- gene_chr$gene_chr[match(gid, gene_chr$id)]
save(data.table(gid, group(chr), as.integer(chr == "chrY")), "gene")
n <- d[, .(genes = .N), by = .(chr, start, end, strand)]
pieces[, genes := 0L]
pieces[n, on = .(chr, start, end, strand), genes := i.genes]
stopifnot(sum(pieces$genes) == nrow(d))

## The published sums of ENSMUSG00000074994.5 also have an exon of only
## ENSMUSG00000118575.1 (gencode_latest_counts_plan.md): with it, that error
## doesn't hide other differences in chr2
if (org == "mouse") {
    w <- pieces[chr == "chr2" & start == 104794503L & strand == "-", which = TRUE]
    stopifnot(length(w) == 1, pieces$genes[w] == 1L)
    pieces[w, genes := 2L]
}

setorder(pieces, i)
save(pieces[, .(paste(chr, start, end, sep = "|"), group(chr), exons, genes)], "pieces")
if (org == "human") save(pieces[, .(paste(chr, start, end, sep = "|"), group(chr), table_exons, genes)], "table_pieces")
message(org, ": ", length(id), " exons, ", nrow(pieces), " disjoint exons, ", length(groups), " groups")
