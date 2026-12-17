## Whether the exon sums of the other 5 annotations of SRP026454 and SRP150244
## (05_other_annotations.sh) are shifted like their G026 exon sums
## (04_tranche4_shift.R): for each sample and annotation, compare the
## published exon sums with the unifier table column of the sample
## (col_rebuilt, its right values) and with the next column (the shift), on
## the rows the unifier table has here: chrM (03_unifier_chrM.sh) and the
## ERCC and SIRV spike-ins.
##
## Writes processed-data/human/04_chrM/05_other_annotations/comparison.tsv:
## project, run, status (G026), annotation, rows compared, rows equal to the
## sample's own column and to the next column, and informative rows (where
## the two columns differ).
##
## Run from this directory: module load conda_R/4.6; Rscript 05_other_annotations.R

library("here")
library("data.table")
library("sessioninfo")

b <- here("processed-data", "human", "04_chrM")
dir_out <- file.path(b, "05_other_annotations")
cols <- fread(file.path(b, "04_tranche4_shift", "columns.tsv.gz"))[project %in% c("SRP026454", "SRP150244")]
print(cols)
stopifnot(!anyNA(cols$col_rebuilt))

read_unifier <- function(f) {
    J <- fread(f, header = FALSE, colClasses = list(character = c(1, 2, 6)))
    for (j in 7:ncol(J)) set(J, j = j, value = as.numeric(J[[j]]))
    J[, exon_id := paste(V2, V3 + 1L, V4, V6, sep = "|")]
    J
}
J <- rbind(
    read_unifier(file.path(b, "03_unifier_chrM", "rejoined.4.chrM.tsv.gz")),
    read_unifier(file.path(dir_out, "rejoined.4.spike_ins.tsv.gz"))
)
stopifnot(!anyDuplicated(J$exon_id))
message("Unifier rows: ", nrow(J))

res <- rbindlist(lapply(list.files(file.path(dir_out, "published"), full.names = TRUE), function(f) {
    a <- sub(".*\\.([A-Z0-9]+)\\.gz$", "\\1", f)
    p <- fread(f, skip = "chromosome", sep = "\t")
    setnames(p, 1, "exon_id")
    p <- p[exon_id %in% J$exon_id]
    j <- J[match(p$exon_id, exon_id)]
    rbindlist(lapply(intersect(names(p)[-1], cols$run), function(r) {
        k <- cols[run == r, col_rebuilt] + 6L ## the sample columns start at V7
        own <- j[[k]]
        nxt <- j[[k + 1L]]
        v <- as.numeric(p[[r]])
        data.table(
            project = cols[run == r, project], run = r, status = cols[run == r, status], annotation = a,
            rows = length(v), equal_own = sum(v == own), equal_next = sum(v == nxt), informative = sum(own != nxt)
        )
    }))
}))
setorder(res, project, run, annotation)
fwrite(res, file.path(dir_out, "comparison.tsv"), sep = "\t")
print(res, nrows = 100)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
