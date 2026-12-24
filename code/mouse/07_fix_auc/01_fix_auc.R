## Writes the recount_qc file of SRP150473 with the values of SRR7334195 that were 0:
## see 01_fix_auc.sh, which runs this script

library("data.table")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_out <- file.path(main, "processed-data/mouse/07_fix_auc/01_fix_auc")
f_qc <- file.path(main, "processed-data/gencode_latest/22_get_recount_qc/mouse/sra.recount_qc.SRP150473.MD.gz")
target <- "SRR7334195"
cols <- c("all_reads_all_bases", "all_reads_annotated_bases", "unique_reads_all_bases", "unique_reads_annotated_bases")
pct <- function(x, y) round(x / y * 100, 2)

auc <- fread(file.path(dir_out, "auc.tsv"))
qc <- fread(f_qc, colClasses = list(character = "external_id"))
## The published name in this file has a typo (Iintron_sum_%), which is kept
c_intron <- grep("^I?intron_sum_%$", names(qc), value = TRUE)
stopifnot(length(c_intron) == 1)

## The other 4 samples must have their published values
m <- match(auc$run, qc$external_id)
same <- vapply(cols, function(i) auc[[i]] == qc[[paste0("bc_auc.", i)]][m], logical(nrow(auc)))
rownames(same) <- auc$run
print(same)
stopifnot(!anyNA(m), all(same[auc$run != target, ]), !any(same[target, ]))

## The formulas of the 3 percentages must give the published values of the others
other <- qc[external_id != target & bc_auc.all_reads_all_bases > 0]
near <- function(x, y) abs(x - y) < 0.006
ok <- other[, near(`bc_auc.all_%`, pct(bc_auc.all_reads_annotated_bases, bc_auc.all_reads_all_bases)) &
    (bc_auc.unique_reads_all_bases == 0 | near(`bc_auc.unique_%`, pct(bc_auc.unique_reads_annotated_bases, bc_auc.unique_reads_all_bases))) &
    near(get(c_intron), pct(intron_sum, bc_auc.all_reads_all_bases))]
message(sum(ok), " of ", nrow(other), " other samples have the published percentages")
stopifnot(all(ok))

lines <- readLines(gzfile(f_qc))
hdr <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
k <- which(qc$external_id == target) + 1
fields <- strsplit(lines[k], "\t", fixed = TRUE)[[1]]
stopifnot(length(k) == 1, length(fields) == length(hdr), fields[match("external_id", hdr)] == target)
tg <- auc[run == target]
new_values <- c(
    setNames(vapply(cols, function(i) format(as.numeric(tg[[i]]), scientific = FALSE), ""), paste0("bc_auc.", cols)),
    "bc_auc.all_%" = sprintf("%.2f", pct(tg$all_reads_annotated_bases, tg$all_reads_all_bases)),
    "bc_auc.unique_%" = sprintf("%.2f", pct(tg$unique_reads_annotated_bases, tg$unique_reads_all_bases)),
    setNames(sprintf("%.2f", pct(as.numeric(fields[match("intron_sum", hdr)]), tg$all_reads_all_bases)), c_intron)
)
i <- match(names(new_values), hdr)
print(data.frame(column = names(new_values), published = fields[i], new = new_values, row.names = NULL))
stopifnot(!anyNA(i), all(as.numeric(fields[i]) == 0))
fields[i] <- new_values
lines[k] <- paste(fields, collapse = "\t")

f_new <- file.path(dir_out, "release/sra/metadata/73/SRP150473/sra.recount_qc.SRP150473.MD.gz")
dir.create(dirname(f_new), recursive = TRUE, showWarnings = FALSE)
con <- gzfile(f_new, "w")
writeLines(lines, con)
close(con)

## Read it back: only those values differ
a <- as.matrix(fread(f_qc, colClasses = "character"))
b <- as.matrix(fread(f_new, colClasses = "character"))
stopifnot(identical(dim(a), dim(b)), identical(colnames(a), colnames(b)))
d <- which(a != b, arr.ind = TRUE)
stopifnot(all(a[d[, 1], "external_id"] == target), setequal(colnames(a)[d[, 2]], names(new_values)))
message("Wrote ", f_new, ": only ", nrow(d), " values of ", target, " differ from the published file")
