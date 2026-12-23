## Compares the end of chrY in the 2020 unifier exon table of a tranche
## (01_table_rows.sh) with the per-run files of its samples (02_per_run_rows.sh).
##
## The table has no sample names, so each column is matched to a sample by its
## chrM values, which 04_chrM checked in the published files. Samples without
## chrM reads, or with the same chrM values as another one, are not matched.
##
## Usage: Rscript 03_compare.R <tranche>
## Writes, in processed-data/human/08_chrY_exons/03_compare:
## * samples.<tranche>.tsv.gz: 1 row per sample: its column in the table (NA if
##   not matched), the chrY exons and how many differ, their sums, and the
##   sample whose own values are the ones in the table (if any), with its column
## * exons.<tranche>.tsv: the chrY exons that differ in any sample
## * published.<tranche>.tsv: for the pilot projects, if the published values
##   are those of the table

library("data.table")
setDTthreads(4)
tranche <- commandArgs(trailingOnly = TRUE)[1]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/human/08_chrY_exons")
dir_out <- file.path(dir_d, "03_compare")
dir.create(dir_out, showWarnings = FALSE)

pieces <- fread(file.path(dir_d, "02_per_run_rows", paste0("pieces.", tranche, ".tsv")), col.names = c("chr", "start", "end"))
runs <- fread(file.path(dir_d, "02_per_run_rows", paste0(tranche, ".tsv.gz")), header = FALSE, sep = "\t", col.names = c("project", "run", "sums"), na.strings = "NA")
n_all <- nrow(runs)
runs <- runs[!is.na(sums)]
stopifnot(n_all == length(readLines(file.path(dir_d, "02_per_run_rows", paste0(tranche, ".list")))))
P <- matrix(as.numeric(unlist(strsplit(runs$sums, ",", fixed = TRUE))), nrow = nrow(pieces))
runs[, sums := NULL]
message(n_all, " samples, ", nrow(runs), " with all their rows")

tab <- fread(file.path(dir_d, "01_table_rows", paste0(tranche, ".tsv.gz")), header = FALSE, sep = "\t")
ex <- tab[, .(chr = V2, start = V3, end = V4, strand = V6)]
tab <- as.matrix(tab[, -(1:6)])
storage.mode(tab) <- "double"
message(nrow(ex), " exons, ", ncol(tab), " columns in the table")

## Each exon is a range of consecutive disjoint exons. These were made by strand,
## but the per-run files do not have it, so exons where disjoint exons of both
## strands overlap are skipped.
pieces[, i := .I]
first <- pieces[ex, on = .(chr, start), i, mult = "first"]
last <- pieces[ex, on = .(chr, end), i, mult = "last"]
overlaps <- pieces[, start < shift(end, fill = 0L), by = chr]$V1
n_overlaps <- c(0, cumsum(overlaps))
ok <- !is.na(first) & !is.na(last)
ok[ok] <- first[ok] <= last[ok]
len <- c(0, cumsum(pieces$end - pieces$start))
ok[ok] <- (len[last[ok] + 1] - len[first[ok]]) == (ex$end - ex$start)[ok] & n_overlaps[last[ok] + 1] == n_overlaps[first[ok] + 1]
message(sum(!ok), " exons skipped")
stopifnot(mean(ok) > 0.8)
ex <- ex[ok]
tab <- tab[ok, , drop = FALSE]
cs <- rbind(0, apply(P, 2, cumsum))
own <- cs[last[ok] + 1, , drop = FALSE] - cs[first[ok], , drop = FALSE]
rm(cs, P)

key <- function(m) apply(m, 2, function(x) if (any(x > 0)) paste(x, collapse = " ") else NA_character_)
M <- ex$chr == "chrM"
k_tab <- key(tab[M, , drop = FALSE])
k_own <- key(own[M, , drop = FALSE])
unique_only <- function(k) replace(k, duplicated(k) | duplicated(k, fromLast = TRUE), NA)
k_tab <- unique_only(k_tab)
k_own <- unique_only(k_own)
runs[, column := ifelse(is.na(k_own), NA, match(k_own, k_tab, incomparables = NA))]
Y <- which(!M)
own_y <- own[Y, , drop = FALSE]
tab_y <- tab[Y, , drop = FALSE]
i <- which(!is.na(runs$column))
d <- own_y[, i, drop = FALSE] != tab_y[, runs$column[i], drop = FALSE]
runs[, `:=`(exons = length(Y), differ = NA_integer_, sum_own = colSums(own_y), sum_table = NA_real_)]
runs[i, `:=`(differ = colSums(d), sum_table = colSums(tab_y[, column, drop = FALSE]))]

## Whose values are they? Only over the exons that differ in some sample
region <- which(rowSums(d) > 0)
exons <- ex[Y][region][, samples := rowSums(d)[region]]
fwrite(exons, file.path(dir_out, paste0("exons.", tranche, ".tsv")), sep = "\t")
bad <- which(runs$differ > 0)
runs[, `:=`(values_of = NA_character_, values_of_column = NA_integer_)]
if (length(bad)) {
    k_o <- unique_only(key(own_y[region, , drop = FALSE]))
    k_t <- key(tab_y[region, runs$column[bad], drop = FALSE])
    m <- match(k_t, k_o, incomparables = NA)
    runs[bad, `:=`(values_of = runs$run[m], values_of_column = runs$column[m])]
}
fwrite(runs, file.path(dir_out, paste0("samples.", tranche, ".tsv.gz")), sep = "\t", na = "NA")
message(
    length(i), " samples matched, ", length(bad), " with wrong chrY exons (", uniqueN(runs$project[bad]), " projects), ",
    sum(!is.na(runs$values_of)), " of them with the values of another sample"
)
if (length(bad)) {
    print(exons[, .(exons = .N, start = min(start), end = max(end))])
    print(runs[bad, .(min_column = min(column), max_column = max(column), columns_in_range = max(column) - min(column) + 1L, samples = .N)])
    print(runs[bad][!is.na(values_of_column), .N, by = .(offset = values_of_column - column)][order(-N)][1:5])
}

## Are the published values those of the table?
pub_dir <- file.path(main, "processed-data/gencode_latest/17_compare_published/published/human")
res <- rbindlist(lapply(unique(runs$project), function(p) {
    f <- file.path(pub_dir, sprintf("sra.exon_sums.%s.G026.gz", p))
    if (!file.exists(f)) return(NULL)
    x <- fread(f, skip = 2, header = TRUE, sep = "\t")
    ids <- ex[Y, paste(chr, start + 1L, end, strand, sep = "|")]
    m <- match(ids, x[[1]])
    r <- runs[project == p & !is.na(column)]
    if (!nrow(r)) return(NULL)
    same <- vapply(seq_len(nrow(r)), function(j) all(x[[r$run[j]]][m] == tab_y[, r$column[j]], na.rm = TRUE), logical(1))
    data.table(project = p, exons = sum(!is.na(m)), samples = nrow(r), wrong = sum(r$differ > 0), published_as_table = sum(same))
}))
fwrite(res, file.path(dir_out, paste0("published.", tranche, ".tsv")), sep = "\t")
print(res)
