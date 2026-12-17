## Where the published chrM exon sums of the 15,472 SRA tranche 4 samples that
## differ from their per-run files (02_compare_chrM.R) come from.
##
## Each sample's chrM exon sums (the 37 G026 exons), published and rebuilt
## from its per-run file, are looked up among the 32,095 columns of the 2020
## unifier exon table of tranche 4 (03_unifier_chrM.sh). Columns are matched
## by all 37 values; samples whose rebuilt values are shared by other columns
## (such as all zeros) cannot be placed.
##
## Writes processed-data/human/04_chrM/04_tranche4_shift/columns.tsv.gz:
## project, run, status (from 02_compare_chrM.R), col_rebuilt and
## col_published (the first column of the unifier table with the same
## values), unique_vector (the rebuilt values are in only one column).
##
## Run from this directory, on a compute node with 48 GB:
##   module load conda_R/4.6; Rscript 04_tranche4_shift.R

library("here")
library("data.table")
library("sessioninfo")

b <- here("processed-data", "human", "04_chrM")
dir_out <- file.path(b, "04_tranche4_shift")
dir.create(dir_out, showWarnings = FALSE)
s <- fread(file.path(b, "02_compare_chrM", "samples.tsv.gz"))
s4 <- s[grepl("sra_human_v3_4/", backup_dir)]

## chrM rows of the unifier table. The counts are converted to numbers, as
## as.matrix() does not handle the integer64 columns of fread().
J <- fread(file.path(b, "03_unifier_chrM", "rejoined.4.chrM.tsv.gz"), header = FALSE, colClasses = list(character = c(1, 2, 6)))
for (j in 7:ncol(J)) set(J, j = j, value = as.numeric(J[[j]]))
message("Unifier chrM rows: ", nrow(J), ", sample columns: ", ncol(J) - 6)
J[, exon_id := paste(V2, V3 + 1L, V4, V6, sep = "|")]

## Published and rebuilt chrM exon sums of the tranche 4 samples
f_pr <- list.files(file.path(b, "01_chrM_counts"), "^per_run\\.[0-9]+\\.tsv\\.gz$", full.names = TRUE)
pr <- rbindlist(lapply(f_pr, function(f) fread(cmd = paste0("zcat ", f, " | grep -E 'project|sra_human_v3_4/'"))))
pr <- pr[paste(backup_dir, attempt) %in% s4[, paste(backup_dir, attempt)]]
pr[, coverage := as.numeric(coverage)]
f_pe <- list.files(file.path(b, "01_chrM_counts"), "^published_exons\\.[0-9]+\\.tsv\\.gz$", full.names = TRUE)
pub <- rbindlist(lapply(f_pe, fread))[project %in% s4$project]
pub[, count := as.numeric(count)]
ex <- unique(pub[, .(exon_id)])
ex[, c("chr", "s1", "e1", "strand") := tstrsplit(exon_id, "|", fixed = TRUE)]
ex[, `:=`(s0 = as.integer(s1) - 1L, e1 = as.integer(e1))]
dj <- unique(pr[, .(start, end, strand)])
m <- ex[, dj[start >= s0 & end <= e1 & strand == .BY$strand, .(start, end)], by = .(exon_id, strand)]
rb <- merge(pr, m, by = c("start", "end", "strand"))[, .(new = sum(coverage)), by = .(run, exon_id)]
R <- dcast(rb, exon_id ~ run, value.var = "new", fill = 0)
P <- dcast(pub, exon_id ~ sample, value.var = "count")
stopifnot(identical(R$exon_id, P$exon_id), all(R$exon_id %in% J$exon_id))

kf <- function(m) apply(m, 2, function(v) paste(sprintf("%.0f", v), collapse = ","))
key_j <- kf(as.matrix(J[match(R$exon_id, exon_id), 7:(ncol(J) - 1)]))
key_r <- kf(as.matrix(R[, -1]))
key_p <- kf(as.matrix(P[, -1]))
dup_j <- key_j[duplicated(key_j)]

x <- s4[, .(project, run, status)]
x[, col_rebuilt := match(key_r[run], key_j)]
x[, col_published := match(key_p[run], key_j)]
x[, unique_vector := !(key_r[run] %in% dup_j)]
setorder(x, col_rebuilt, na.last = TRUE)
fwrite(x, file.path(dir_out, "columns.tsv.gz"), sep = "\t")

message("Samples whose rebuilt / published chrM exon sums are a column of the unifier table:")
print(x[, .(samples = .N, rebuilt_found = sum(!is.na(col_rebuilt)), published_found = sum(!is.na(col_published))), by = status])
y <- x[unique_vector & !is.na(col_rebuilt) & !is.na(col_published)]
message("Column offset (published column - rebuilt column), samples with unique values:")
print(y[, .N, by = .(status, offset = col_published - col_rebuilt)][order(-N)][1:6])
message("Rebuilt columns by status:")
print(x[!is.na(col_rebuilt), .(min_col = min(col_rebuilt), max_col = max(col_rebuilt), n = .N), by = status])
message("Samples around the start of the shift and at the end of the table:")
print(x[col_rebuilt %between% c(16615, 16628) | col_rebuilt >= 32090])

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
