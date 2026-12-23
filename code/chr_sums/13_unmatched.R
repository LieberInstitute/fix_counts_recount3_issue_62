## The samples that 06_compare_tables.R didn't match with a column of the 2020
## unifier tables, because other samples have the same sums, or because no column
## has them: is there a free column (of any tranche) with exactly their sums in all
## the chromosomes, for as many samples as have those sums? In tranches 4 and 9, the
## columns after the shift are compared without the chromosomes that have errors.
##
## Usage: Rscript 13_unmatched.R
## Writes processed-data/chr_sums/13_unmatched.tsv: 1 row per sample, with the
## number of samples and free columns with the same sums

library("data.table")
setDTthreads(4)
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
groups <- fread(file.path(dir_d, "00_rows/human.groups.tsv"))$name
G <- length(groups)
s <- rbindlist(lapply(0:9, function(t) fread(file.path(dir_d, "06_compare_tables", paste0(t, ".samples.tsv.gz")), na.strings = "NA")[, tranche := t]))
tab <- rbindlist(lapply(0:9, function(t) {
    x <- fread(file.path(dir_d, "05_human_tables", paste0(t, ".tsv")), header = FALSE, colClasses = "numeric", col.names = c("column", groups))
    x[!column %in% s[tranche == t, column]][, table := t]
}))
u <- s[is.na(column), .(project, sample, tranche)]
per_run <- rbindlist(lapply(
    list.files(file.path(dir_d, "03_per_run"), "^human\\.human\\.[0-9]+\\.tsv\\.gz$", full.names = TRUE),
    function(f) fread(f, header = FALSE, sep = "\t", select = 1:(3 + G), colClasses = list(character = 1:3, numeric = seq_len(G) + 3))[V2 %in% u$sample]
))
setnames(per_run, c("project", "sample", "status", groups))
u <- per_run[u, on = .(project, sample)]
u[, reads := rowSums(as.matrix(.SD)) > 0, .SDcols = groups]
sets <- list(all = groups, not_chrY = setdiff(groups, "chrY"), before_chr5 = paste0("chr", c(1:4, 10:22)), after_chr5 = paste0("chr", c(6:9, "X", "Y", "M")))
for (i in names(sets)) {
    k_t <- do.call(paste, tab[, sets[[i]], with = FALSE])
    k_u <- do.call(paste, u[, sets[[i]], with = FALSE])
    u[, (paste0("columns_", i)) := as.vector(table(factor(k_t, unique(c(k_t, k_u))))[k_u])]
    u[, (paste0("samples_", i)) := as.vector(table(k_u)[k_u])]
    first <- tab$table[match(k_u, k_t)]
    u[, (paste0("table_", i)) := first]
}
u[, result := fcase(
    !reads, "no reads",
    columns_all >= samples_all & table_all == tranche, "right",
    columns_all >= samples_all, "right, in another table",
    tranche == 9 & columns_not_chrY >= samples_not_chrY, "right except in chrY",
    tranche == 4 & columns_after_chr5 >= samples_after_chr5, "right after the shift in chr5",
    columns_all > 0, "fewer columns than samples",
    default = "no column"
)]
print(dcast(u[, .N, by = .(tranche, result)], result ~ tranche, value.var = "N", fill = 0L))
print(u[tranche == 9, .N, by = .(result, table_all, table_not_chrY)])
fwrite(u[, !groups, with = FALSE], file.path(dir_d, "13_unmatched.tsv"), sep = "\t")
message(u[result %in% c("no column", "fewer columns than samples"), .N], " samples not explained")

## Projects with errors that are not in the list to remake (11_list_projects.sh)
p <- fread(file.path(dir_d, "11_remake/projects.tsv"), header = FALSE)$V2
d <- rbind(
    rbindlist(lapply(c(4, 9), function(t) fread(file.path(dir_d, "06_compare_tables", paste0(t, ".differences.tsv.gz")))[, .(project, sample)])),
    u[result %in% c("right except in chrY", "right after the shift in chr5"), .(project, sample)]
)
message("Projects with errors that are not in the list to remake:")
print(unique(d)[!project %in% p, .(samples = .N), by = project])
