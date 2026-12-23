## Where are the errors at the end of chrY in the 354 mouse projects of tranche 8
## that 04_compare.R found, and whose values do they have?
##
## Takes 1 of every 10 affected samples, and compares each published chrY exon
## (02_published.sh) with the sum of its disjoint exons in the per-run file. Then
## looks for the published values of the wrong exons in all the read samples of
## the tranche.
##
## Usage: Rscript 07_mouse_chrY.R
## Writes processed-data/chr_sums/07_mouse_chrY/exons.tsv (the exons that differ)
## and projects.tsv (all the mouse projects with errors that were not remade)

library("data.table")
library("parallel")
setDTthreads(1)
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
dir_out <- file.path(dir_d, "07_mouse_chrY")
dir.create(dir_out, showWarnings = FALSE)
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))

remade <- unique(fread(file.path(dir_d, "01_list_files/remade.tsv"), header = FALSE)[V1 == "mouse", V3])
d <- fread(file.path(dir_d, "04_compare/published.mouse.samples.tsv.gz"))[!project %in% remade]
list_all <- fread(cmd = sprintf("zcat '%s' | awk -F'\\t' '$1 == \"mouse\" && $6 != \"download\"'", file.path(main, "processed-data/gencode_latest/15_list_samples/bigwigs.tsv.gz")), header = FALSE)[, .(project = V3, sample = V7, dir = V5)]
p <- d[, .(affected = uniqueN(sample), chromosomes = paste(unique(chr), collapse = ",")), by = project]
p <- merge(p, list_all[, .(samples = .N), by = project], by = "project")
fwrite(p[, .(project, samples, affected, chromosomes)], file.path(dir_out, "projects.tsv"), sep = "\t")

d <- unique(d[chr == "chrY" & type == "exon", .(project, sample)])[seq(1, .N, by = 10)]
d <- list_all[d, on = .(project, sample)]
message(nrow(d), " samples of ", uniqueN(d$project), " projects")

refs <- file.path(main, "raw-data/recount3/monorail-external/grcm38_unify/exons.w_header.bed.gz")
pieces <- fread(cmd = sprintf("zcat '%s' | tail -n +2 | cut -f 1-3,6", refs), col.names = c("chr", "start", "end", "strand"))[chr == "chrY"]
pieces[, row := .I]
setorder(pieces, strand, start)
pieces[, k := .I]
ex <- fread(file.path(dir_d, "00_rows/mouse.exon.tsv"), header = FALSE, sep = "\t")[V3 == 1, V1]
id <- as.data.table(tstrsplit(ex, "|", fixed = TRUE, type.convert = FALSE))
setnames(id, c("chr", "start", "end", "strand"))
id[, `:=`(start = as.integer(start) - 1L, end = as.integer(end))]
first <- pieces[id, on = .(strand, start), k]
last <- pieces[id, on = .(strand, end), k]

own <- function(dir) {
    f <- list.files(dir, "\\.all\\.exon_bw_count\\.zst$", full.names = TRUE)
    x <- fread(cmd = sprintf("zstd -dcq '%s' | grep '^chrY'", f), header = FALSE)$V4
    stopifnot(length(x) == nrow(pieces))
    cs <- c(0, cumsum(as.numeric(x[pieces$row])))
    cs[last + 1] - cs[first]
}
E <- do.call(cbind, mclapply(d$dir, own, mc.cores = cores))
A <- do.call(cbind, mclapply(split(d, d$project)[unique(d$project)], function(x) {
    y <- fread(cmd = sprintf("zcat '%s' | grep -v '^##'", file.path(dir_d, "02_published/published", paste0("mouse.sra.exon.", x$project[1], ".chrY.gz"))), sep = "\t", header = TRUE)
    stopifnot(identical(y[[1]], ex))
    as.matrix(y[, x$sample, with = FALSE])
}, mc.cores = cores))
d <- d[order(match(project, unique(project)))]
stopifnot(identical(dim(A), dim(E)))
wrong <- A != E
r <- data.table(id, samples = rowSums(wrong), with_reads = rowSums(E > 0 | A > 0))
r <- r[samples > 0]
fwrite(r, file.path(dir_out, "exons.tsv"), sep = "\t")
message(nrow(r), " of ", length(ex), " chrY exons differ, from ", min(r$start) + 1, " to ", max(r$end))
print(r[order(start)][1:8])
right_after <- id[!paste(start, end, strand) %in% r[, paste(start, end, strand)] & end > min(r$start)]
message(nrow(right_after), " other exons end after the first one; with reads: ", sum(rowSums(E[id$end > min(r$start), ] > 0) > 0 & rowSums(wrong[id$end > min(r$start), ]) == 0))
region <- which(rowSums(wrong) > 0)
message("Samples with some reads in these exons: ", sum(colSums(E[region, ]) > 0), "; all their exons outside the region right: ", all(!wrong[-region, ]))
