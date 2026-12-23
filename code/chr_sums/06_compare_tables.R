## Compares the sums by chromosome of the columns of the 2020 unifier table of a
## tranche (05_human_tables.sh) with those of the per-run files of its samples
## (03_per_run.sh, set human).
##
## The table has no sample names. code/human/08_chrY_exons matched most of its
## columns with the chrM values; the others are matched here if their sums in
## chr1 to chrX are those of only 1 sample.
##
## Usage: Rscript 06_compare_tables.R <tranche>
## Writes, in processed-data/chr_sums/06_compare_tables, <tranche>.samples.tsv.gz
## (project, sample, column, how it was matched, and the chromosomes that differ)
## and <tranche>.differences.tsv.gz (1 row per sample and chromosome)

library("data.table")
setDTthreads(4)
tranche <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
dir_out <- file.path(dir_d, "06_compare_tables")
dir.create(dir_out, showWarnings = FALSE)
groups <- fread(file.path(dir_d, "00_rows/human.groups.tsv"))$name
G <- length(groups)

tab <- as.matrix(fread(file.path(dir_d, "05_human_tables", paste0(tranche, ".tsv")), header = FALSE, colClasses = "numeric"))[, -1]
colnames(tab) <- groups
samples <- fread(file.path(main, "processed-data/human/08_chrY_exons/03_compare", paste0("samples.", tranche, ".tsv.gz")), na.strings = "NA")[, .(project, sample = run, column)]
list_all <- fread(file.path(main, "processed-data/human/08_chrY_exons/02_per_run_rows", paste0(tranche, ".list")), header = FALSE)[, .(project = V1, sample = V2)]
samples <- samples[list_all, on = .(project, sample)]
per_run <- rbindlist(lapply(
    list.files(file.path(dir_d, "03_per_run"), "^human\\.human\\.[0-9]+\\.tsv\\.gz$", full.names = TRUE),
    fread, header = FALSE, sep = "\t", select = 1:(3 + G), colClasses = list(character = 1:3, numeric = seq_len(G) + 3)
))
setnames(per_run, c("project", "sample", "status", groups))
i <- match(paste(samples$project, samples$sample), paste(per_run$project, per_run$sample))
message(sum(is.na(i)), " samples without per-run sums. Status:")
samples[, status := per_run$status[i]]
print(samples[, .N, by = status])
own <- as.matrix(per_run[i, ..groups])
rm(per_run)
message(nrow(samples), " samples, ", nrow(tab), " columns in the table")

## Match the other columns
key <- function(m) apply(m[, 1:23, drop = FALSE], 1, function(x) if (anyNA(x) || all(x == 0)) NA_character_ else paste(x, collapse = " "))
samples[, matched_by := ifelse(is.na(column), NA_character_, "chrM")]
free <- setdiff(seq_len(nrow(tab)), samples$column)
w <- samples[is.na(column), which = TRUE]
k_t <- key(tab[free, , drop = FALSE])
k_o <- key(own[w, , drop = FALSE])
k_t[duplicated(k_t) | duplicated(k_t, fromLast = TRUE)] <- NA
k_o[duplicated(k_o) | duplicated(k_o, fromLast = TRUE)] <- NA
m <- match(k_o, k_t, incomparables = NA)
samples[w[!is.na(m)], `:=`(column = free[m[!is.na(m)]], matched_by = "chr1 to chrX")]
free <- setdiff(seq_len(nrow(tab)), samples$column)
message("Matched by:")
print(samples[, .(samples = .N, with_reads = sum(rowSums(own[.I, , drop = FALSE]) > 0, na.rm = TRUE)), by = matched_by])
message(length(free), " columns not matched, ", sum(rowSums(tab[free, , drop = FALSE]) > 0), " of them with reads")

s <- samples[, which(!is.na(column) & status %in% c("ok", "empty"))]
A <- tab[samples$column[s], , drop = FALSE]
B <- own[s, , drop = FALSE]
x <- which(A != B, arr.ind = TRUE)
d <- data.table(samples[s[x[, 1]], .(project, sample, column)], chr = groups[x[, 2]], table = A[x], expected = B[x])
d[, rel_diff := abs(table - expected) / pmax(table, expected)]
samples[d[, .(chr = paste(intersect(groups, chr), collapse = ",")), by = .(project, sample)], on = .(project, sample), differ := i.chr]
samples[, compared := seq_len(.N) %in% s]
message(length(s), " samples compared, ", uniqueN(d$sample), " differ")
print(d[, .(projects = uniqueN(project), samples = .N, min_column = min(column), max_column = max(column), median_rel_diff = median(rel_diff)), by = chr])
fwrite(samples, file.path(dir_out, paste0(tranche, ".samples.tsv.gz")), sep = "\t", na = "NA")
fwrite(d, file.path(dir_out, paste0(tranche, ".differences.tsv.gz")), sep = "\t")
