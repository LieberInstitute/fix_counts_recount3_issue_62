## Which disjoint exons make each gene of the 6 human annotations, for remake.c, as
## 10_row_maps.R does for the exons.
##
## Usage: Rscript 16_gene_maps.R (after 15_download_genes.sh)
## Writes processed-data/chr_sums/10_row_maps/human.gene.<annotation>.tsv (not in
## git)

library("data.table")
setDTthreads(4)
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
refs <- file.path(main, "raw-data/recount3/monorail-external/hg38_unify")

k <- fread(file.path(dir_d, "10_row_maps/human.pieces.tsv"), header = FALSE, sep = "\t", col.names = c("piece", "k"))
rows <- fread(cmd = sprintf("zcat '%s' | tail -n +2 | cut -f 1-3,6", file.path(refs, "exons.w_header.bed.gz")), col.names = c("chr", "start", "end", "strand"))
stopifnot(identical(rows[, paste(chr, start, end, sep = "|")], k$piece))
rows[, k := k$k]
## By sorted position: consecutive positions are neighbors in chromosome and strand
setorder(rows, k)
bed <- fread(file.path(refs, "disjoint2exons2genes.bed"), header = FALSE, sep = "\t", select = c(1:3, 6, 10), col.names = c("chr", "start", "end", "strand", "id"))
bed <- unique(bed)

for (a in c("G026", "G029", "F006", "R109", "ERCC", "SIRV")) {
    gid <- fread(cmd = sprintf("zcat '%s' | tail -n +4 | cut -f 1", file.path(dir_d, "15_fix_genes/published", paste0("sra.gene_sums.SRP076277.", a, ".gz"))), header = FALSE, sep = "\t")$V1
    ## The ids of the BED file have the annotation: ENSG00000223972.5.G026,
    ## MIR210.R109.chr11
    d <- if (a %in% c("ERCC", "SIRV")) bed[id %in% gid] else bed[grepl(paste0("\\.", a, "(\\.|$)"), id)][, id := sub(paste0("\\.", a, "(\\.|$)"), "\\1", id)]
    stopifnot(setequal(d$id, gid), !anyDuplicated(gid))
    d[rows, on = .(chr, start, end, strand), k := i.k]
    stopifnot(!anyNA(d$k), !anyDuplicated(d[, .(id, k)]))
    setorder(d, id, k)
    d[, range := cumsum(k != shift(k, fill = -2L) + 1L), by = id]
    d <- d[, .(first = min(k), last = max(k)), by = .(id, chr, range)]
    if (a == "R109") {
        ## The BED file lacks the middle of most microRNA hairpins, between the 2
        ## mature microRNAs. The published counts lack it too, except in these 6
        ## genes, whose counts are those of the whole hairpin in all the samples of
        ## SRP076277 with reads there
        whole <- c("MIR4726.chr17", "MIR1229.chr5", "MIR877.chr6", "MIR4646.chr6", "MIR6892.chr7", "MIR7160.chr8")
        stopifnot(whole %in% d$id)
        d <- rbind(d[!id %in% whole], d[id %in% whole, .(range = 1L, first = min(first), last = max(last)), by = .(id, chr)])
        setorder(d, id, first)
        stopifnot(d[id %in% whole, all(rows$end[last + 1L] - rows$start[first + 1L] <= 200L & rows$chr[last + 1L] == chr)])
    }
    d <- d[, .(n = .N, ranges = paste(first, last, sep = "\t", collapse = "\t")), by = .(id, chr)]
    stopifnot(!anyDuplicated(d$id))
    fwrite(d[match(gid, id)], file.path(dir_d, "10_row_maps", paste0("human.gene.", a, ".tsv")), sep = "\t", col.names = FALSE, quote = FALSE)
    message(a, ": ", length(gid), " genes")
}
