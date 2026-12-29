## Genes that have the same exons in the old and the new annotation, for 06_weights.py.
## Usage: see 06_weights.sh
library("data.table")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_c <- file.path(main, "processed-data/gencode_latest/14_count_maps")
gene_blocks <- function(set, id) {
    bed <- fread(file.path(dir_c, paste0(set, ".bed")))
    m <- readRDS(file.path(dir_c, paste0(set, ".rds")))[[id]]
    gene <- rep(seq_along(m$gene_ids), diff(c(0, m$gene_last_block)))
    x <- paste(bed$V1[m$block$first], bed$V2[m$block$first], bed$V3[m$block$last])
    if (ncol(bed) >= 6) x <- paste(x, bed$V6[m$block$first])
    setNames(vapply(split(x, gene), paste, "", collapse = ";"), m$gene_ids)
}
for (o in c("human", "mouse")) {
    a <- gene_blocks(paste0("old_", o), c(human = "G026", mouse = "M023")[[o]])
    b <- gene_blocks(paste0("new_", o), c(human = "G050", mouse = "M025")[[o]])
    i <- which(a %in% b & !duplicated(a) & !a %in% b[duplicated(b)])
    d <- data.table(old = names(a)[i], new = names(b)[match(a[i], b)])
    stopifnot(!anyDuplicated(d$old), !anyDuplicated(d$new))
    fwrite(d, file.path(main, "processed-data/final_checks/06_weights", paste0("same_genes.", o, ".tsv")), sep = "\t", col.names = FALSE)
    message(o, ": ", nrow(d), " genes")
}
