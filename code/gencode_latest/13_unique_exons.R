## gencode_latest_counts_plan.md, steps 1.3 and 1.4 (decisions of 2026-12-22):
## writes, for one organism, the files that the new counts are made with (see
## 13_unique_exons.sh).
##
## * release/<organism>/annotations: the recount3 gene and exon GTF files.
##   - human: G050 (GENCODE v50) and R202611 (RefSeq GCF_000001405.40-RS_2026_11)
##   - mouse: M025 (GENCODE M25)
##   The exon files have one row per unique exon (chromosome, start, end and
##   strand), with the ids of all its genes, transcripts and exons separated by
##   commas. G026 and the other current annotations have one row per transcript.
## * <organism>.disjoint.bed: the pieces that result from splitting all the
##   exons (of G050 and R202611 together, in human) at every exon start and end,
##   without strand, as coverage has none. megadepth sums the BigWig files over
##   these.
## * <annotation>.exon_map.tsv.gz: the first and last piece of each exon, in the
##   order of the exon GTF file
## * <annotation>.gene_map.tsv.gz: the first and last piece of each block of the
##   union of the exons of each gene, with the number of its row in the gene GTF
##   file
##
## Usage: Rscript 13_unique_exons.R <human|mouse>

library("data.table")
setDTthreads(4)

org <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_in <- file.path(main, "processed-data/gencode_latest/05_get_annotations")
dir_out <- file.path(main, "processed-data/gencode_latest/13_unique_exons")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
genome <- fread(file.path(main, if (org == "mouse") {
    "processed-data/mouse/01_setup/02_get_unify_refs/grcm38_unify"
} else {
    "processed-data/human/07_realign/00_get_unify_refs/hg38_unify"
}, "recount_pump.chr_sizes.tsv"), header = FALSE, col.names = c("chr", "size"))
annotations <- if (org == "mouse") {
    list(M025 = "gencode/gencode.vM25.primary_assembly.annotation.gtf.gz")
} else {
    list(
        G050 = "gencode/gencode.v50.primary_assembly.annotation.gtf.gz",
        R202611 = "refseq/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz"
    )
}

## Gene or exon rows, with the attributes in their own columns
read_rows <- function(f, type, keys) {
    prog <- tempfile(fileext = ".awk")
    writeLines(c(
        'function val(k,   m) {',
        '    m = match($9, "(^|; ?)" k " \\"[^\\"]*\\"")',
        '    if (!m) return "NA"',
        '    m = substr($9, RSTART, RLENGTH); sub(/^[^"]*"/, "", m); sub(/"$/, "", m)',
        '    return m == "" ? "NA" : m',
        '}',
        'BEGIN { FS = OFS = "\\t"; n = split(keys, k, ",") }',
        '/^#/ || $3 != type { next }',
        '{ x = $1 OFS $2 OFS $4 OFS $5 OFS $7; for (i = 1; i <= n; i++) x = x OFS val(k[i]); if (type == "gene") x = x OFS $9; print x }'
    ), prog)
    x <- fread(
        cmd = sprintf("zcat '%s' | awk -v type=%s -v keys=%s -f %s", f, type, paste(keys, collapse = ","), prog),
        sep = "\t", header = FALSE, quote = "", na.strings = "NA",
        col.names = c("chr", "src", "start", "end", "strand", keys, if (type == "gene") "attr")
    )
    x
}
paste_unique <- function(x) paste(unique(x[!is.na(x)]), collapse = ",")

## Names of the sequences in the genome that the samples were aligned to
rename_chr <- function(chr, refseq) {
    u <- unique(chr)
    if (refseq) {
        r <- fread(
            cmd = sprintf("grep -v '^#' '%s'", file.path(dir_in, "refseq/GCF_000001405.40_GRCh38.p14_assembly_report.txt")),
            sep = "\t", header = FALSE, quote = ""
        )
        new <- r$V10[match(u, r$V7)]
    } else {
        new <- vapply(u, function(k) {
            if (k %in% genome$chr) return(k)
            hit <- grep(paste0("_", sub(".", "v", k, fixed = TRUE), "(_random)?$"), genome$chr, value = TRUE)
            if (length(hit) == 1) hit else NA_character_
        }, "")
    }
    new[!new %in% genome$chr] <- NA
    new[match(chr, u)]
}

## Union of the exons of each gene
gene_blocks <- function(ex) {
    x <- unique(ex[, .(gene_id, start, end)])
    setorder(x, gene_id, start, end)
    x[, prev := shift(cummax(end), fill = -1L), by = gene_id]
    x[, block := cumsum(start > prev + 1L), by = gene_id]
    x[, .(start = min(start), end = max(end)), by = .(gene_id, block)]
}

results <- lapply(names(annotations), function(id) {
    f <- file.path(dir_in, annotations[[id]])
    refseq <- grepl("^R", id)
    message(Sys.time(), " reading ", id)
    keys <- if (refseq) {
        c("gene_id", "gene", "gene_biotype", "db_xref", "description")
    } else {
        c("gene_id", "gene_name", "gene_type")
    }
    g <- read_rows(f, "gene", keys)
    ex <- read_rows(f, "exon", c("gene_id", "transcript_id", if (!refseq) "exon_id"))
    n_all <- c(genes = nrow(g), exon_rows = nrow(ex))
    g[, chr := rename_chr(chr, refseq)]
    ex[, chr := rename_chr(chr, refseq)]
    message(sum(is.na(g$chr)), " genes on sequences that are not in the genome")
    stopifnot(refseq || !anyNA(g$chr))
    g <- g[!is.na(chr)]
    ex <- ex[!is.na(chr)]

    ## RefSeq has genes without exon rows. As in R109, use the gene as an exon.
    no_exons <- g[!gene_id %in% ex$gene_id]
    message(nrow(no_exons), " genes without exon rows")
    if (nrow(no_exons)) {
        stopifnot(refseq)
        print(no_exons[, .N, by = gene_biotype][order(-N)])
        ex <- rbind(ex, no_exons[, .(chr, src, start, end, strand, gene_id, transcript_id = gene_id)])
    }
    if (refseq) {
        setnames(g, c("gene", "gene_biotype"), c("gene_name", "gene_type"))
        ex[, exon_id := NA_character_]
        ## rebuild the attributes: NCBI's have repeated keys and semicolons
        clean <- function(x) gsub(";", ",", x, fixed = TRUE)
        xrefs <- vapply(
            regmatches(g$attr, gregexpr('db_xref "[^"]*"', g$attr)),
            function(x) paste(gsub('db_xref "|"', "", x), collapse = ","), ""
        )
        g[, attr := paste0(
            sprintf('gene_id "%s"; gene_type "%s"; gene_name "%s";', gene_id, gene_type, gene_name),
            ifelse(nzchar(xrefs), sprintf(' db_xref "%s";', xrefs), ""),
            ifelse(is.na(description), "", sprintf(' description "%s";', clean(description)))
        )]
    }
    stopifnot(
        !anyDuplicated(g$gene_id), all(ex$gene_id %in% g$gene_id),
        !anyNA(ex$transcript_id), all(ex$strand %in% c("+", "-")),
        ## each gene is on one sequence
        !anyDuplicated(unique(ex[, .(gene_id, chr)])$gene_id)
    )

    blocks <- gene_blocks(ex)
    blocks[g, chr := i.chr, on = "gene_id"]
    g[blocks[, .(bp = sum(end - start + 1L)), by = gene_id], bp_length := i.bp, on = "gene_id"]
    setorder(g, chr, start, end, gene_id)
    g[, row := .I]
    blocks[g, row := i.row, on = "gene_id"]
    setorder(blocks, row, start)

    message(Sys.time(), " unique exons of ", id)
    ex[g, `:=`(gene_name = i.gene_name, gene_type = i.gene_type), on = "gene_id"]
    setorder(ex, chr, start, end, strand, gene_id)
    ue <- ex[, .(
        src = src[1], n_genes = uniqueN(gene_id),
        gene_id = paste_unique(gene_id), gene_type = paste_unique(gene_type),
        gene_name = paste_unique(gene_name), transcript_id = paste_unique(transcript_id),
        exon_id = paste_unique(exon_id)
    ), by = .(chr, start, end, strand)]
    ue[, attr := sprintf(
        'gene_id "%s"; transcript_id "%s"; gene_type "%s"; gene_name "%s";%s recount_exon_id "%s|%d|%d|%s";',
        gene_id, transcript_id, gene_type, gene_name,
        if (refseq) "" else sprintf(' exon_id "%s";', exon_id), chr, start, end, strand
    )]

    header <- system(sprintf("zcat '%s' | head -20 | grep '^#'", f), intern = TRUE)
    write_gtf <- function(x, type, score, note) {
        d <- file.path(dir_out, "release", org, "annotations", paste0(type, "_sums"))
        dir.create(d, showWarnings = FALSE, recursive = TRUE)
        out <- file.path(d, sprintf("%s.%s_sums.%s.gtf", org, type, id))
        writeLines(c(sub("^#+!?", "##", header), note), out)
        fwrite(
            data.table(x$chr, x$src, type, x$start, x$end, score, x$strand, ".", x$attr),
            out, append = TRUE, sep = "\t", quote = FALSE, col.names = FALSE
        )
        system2("gzip", c("-f", shQuote(out)))
        message(basename(out), ".gz: ", nrow(x), " rows, ", file.size(paste0(out, ".gz")), " bytes")
    }
    write_gtf(g, "gene", g$bp_length, "##recount3: the score is bp_length, the length of the union of the exons of the gene")
    write_gtf(ue, "exon", ue$end - ue$start + 1L, "##recount3: one row per unique exon, with the ids of all its genes, transcripts and exons separated by commas")
    print(data.table(
        annotation = id, genes_in_file = n_all[["genes"]], exon_rows_in_file = n_all[["exon_rows"]],
        genes = nrow(g), exon_rows = nrow(ex), unique_exons = nrow(ue), exons_of_2_or_more_genes = sum(ue$n_genes > 1)
    ))
    list(
        summary = data.table(
            annotation = id, genes_in_file = n_all[["genes"]], exon_rows_in_file = n_all[["exon_rows"]],
            genes = nrow(g), genes_without_exon_rows = nrow(no_exons), exon_rows = nrow(ex),
            unique_exons = nrow(ue), exons_of_2_or_more_genes = sum(ue$n_genes > 1)
        ),
        genes = g[, .(gene_id, row, bp_length)], blocks = blocks,
        exons = ue[, .(chr, start, end, strand)]
    )
})
names(results) <- names(annotations)

message(Sys.time(), " disjoint exons")
x <- unique(rbindlist(lapply(results, function(r) r$exons[, .(chr, start, end)])))
stopifnot(all(x$end <= genome$size[match(x$chr, genome$chr)]))
## number of exons that cover each piece between 2 cut points
cuts <- rbind(x[, .(chr, pos = start, d = 1L)], x[, .(chr, pos = end + 1L, d = -1L)])
cuts <- cuts[, .(d = sum(d)), keyby = .(chr, pos)]
cuts[, `:=`(depth = cumsum(d), end = shift(pos, type = "lead") - 1L), by = chr]
pieces <- cuts[depth > 0, .(chr, start = pos, end)]
pieces[, i := .I]
fwrite(pieces[, .(chr, start - 1L, end)], file.path(dir_out, paste0(org, ".disjoint.bed")), sep = "\t", col.names = FALSE)

## first and last piece of each region, and a check of their total length
map_pieces <- function(r) {
    first <- pieces[r, on = .(chr, start), i]
    last <- pieces[r, on = .(chr, end), i]
    stopifnot(!anyNA(first), !anyNA(last), all(last >= first))
    len <- c(0, cumsum(as.numeric(pieces$end - pieces$start + 1L)))
    stopifnot(all(len[last + 1] - len[first] == r$end - r$start + 1L))
    data.table(first, last)
}
summ <- rbindlist(lapply(names(results), function(id) {
    r <- results[[id]]
    em <- map_pieces(r$exons)
    fwrite(em, file.path(dir_out, paste0(id, ".exon_map.tsv.gz")), sep = "\t")
    gm <- map_pieces(r$blocks)
    fwrite(cbind(row = r$blocks$row, gm), file.path(dir_out, paste0(id, ".gene_map.tsv.gz")), sep = "\t")
    r$summary
}))
summ[, disjoint_exons_of_organism := nrow(pieces)]
print(t(summ))
fwrite(summ, file.path(dir_out, paste0("summary.", org, ".tsv")), sep = "\t")

## recount3 reads these files with rtracklayer
for (id in names(results)) {
    for (type in c("gene", "exon")) {
        gr <- rtracklayer::import(file.path(
            dir_out, "release", org, "annotations", paste0(type, "_sums"),
            sprintf("%s.%s_sums.%s.gtf.gz", org, type, id)
        ))
        r <- results[[id]]
        if (type == "gene") {
            stopifnot(identical(gr$gene_id, r$genes$gene_id), all(gr$score == r$genes$bp_length))
        } else {
            stopifnot(identical(gr$recount_exon_id, r$exons[, paste(chr, start, end, strand, sep = "|")]))
        }
        message(id, " ", type, ": rtracklayer reads the same ids; columns: ", paste(colnames(S4Vectors::mcols(gr)), collapse = " "))
    }
}
message(Sys.time(), " done")
print(sessionInfo())
