## Phase 2 of human_plan.md, fix 2 (UNIQUE files): the UNIQUE.MM junction
## files of BSP1_DLPFC, BSP2_DLPFC and BSP2_HIPPO have the same extra empty
## columns as their ALL.MM files (08_bsp_fix_mm.R), and their UNIQUE.ID
## files are the same as their ALL.ID files.
##
## recount_qc has no totals for the UNIQUE counts, so for each project this
## checks the UNIQUE.MM file against the published ALL.MM file instead:
## * same dimensions, and the same columns with counts
## * every UNIQUE entry has an ALL entry in the same row and column, with a
##   count that is not larger (UNIQUE counts are those of the reads that
##   align uniquely), so each UNIQUE column is the same sample as the ALL
##   column with the same number
## Then it writes a new UNIQUE.MM with only the columns with counts, as
## 08_bsp_fix_mm.R does for ALL.MM, and reads it back to check its
## dimensions and column totals. UNIQUE.ID and UNIQUE.RR stay as published.
##
## Uses the published UNIQUE.MM and UNIQUE.ID files (1.39 GB, downloaded on
## 2026-12-21 to processed-data/human/02_junctions/09_bsp_unique/published,
## not in git) and the ALL files of 08_bsp_fix_mm.R.
##
## Writes, to processed-data/human/02_junctions/08_bsp_fix_mm/:
## * release/LIBD/junctions/<lo>/<project>/LIBD.junctions.<project>.UNIQUE.MM.gz
##   (not in git)
## * checks_unique.tsv: one row per project with the results of the checks
##
## Run from this directory, on a compute node with 96 GB:
##   module load conda_R/4.6; Rscript 09_bsp_fix_unique.R

library("here")
library("data.table")
library("sessioninfo")

dir_u <- here("processed-data", "human", "02_junctions", "09_bsp_unique", "published")
dir_out <- here("processed-data", "human", "02_junctions", "08_bsp_fix_mm")
projects <- c(
    BSP1_DLPFC = here("processed-data", "human", "02_junctions", "08_bsp1", "published"),
    BSP2_DLPFC = here("processed-data", "human", "02_junctions", "04_bsp2", "published"),
    BSP2_HIPPO = here("processed-data", "human", "02_junctions", "04_bsp2", "published")
)

read_mm_entries <- function(f) {
    fread(cmd = paste("zcat", f, "| grep -v '^%' | tail -n +2"), header = FALSE, col.names = c("i", "j", "x"))
}
read_hdr <- function(f) {
    hdr <- readLines(gzfile(f), n = 3)
    stopifnot(grepl("^%", hdr[1:2]), !grepl("^%", hdr[3]), grepl("\t", hdr[3]))
    list(hdr = hdr, dims = as.numeric(strsplit(hdr[3], "\t", fixed = TRUE)[[1]]))
}

checks <- rbindlist(lapply(names(projects), function(p) {
    lo <- substr(p, nchar(p) - 1, nchar(p))
    f_all <- file.path(projects[[p]], paste0("LIBD.junctions.", p, ".ALL.MM.gz"))
    f_uni <- file.path(dir_u, paste0("LIBD.junctions.", p, ".UNIQUE.MM.gz"))
    ids <- fread(file.path(dir_u, paste0("LIBD.junctions.", p, ".UNIQUE.ID.gz")))$rail_id
    stopifnot(identical(ids, fread(file.path(projects[[p]], paste0("LIBD.junctions.", p, ".ALL.ID.gz")))$rail_id))

    h_all <- read_hdr(f_all)
    h_uni <- read_hdr(f_uni)
    stopifnot(identical(h_all$dims[1:2], h_uni$dims[1:2]))
    uni <- read_mm_entries(f_uni)
    all <- read_mm_entries(f_all)
    stopifnot(nrow(uni) == h_uni$dims[3])
    with_counts <- sort(unique(uni$j))
    stopifnot(identical(with_counts, sort(unique(all$j))), length(with_counts) == length(ids))
    message(p, ": UNIQUE.MM ", h_uni$dims[1], " x ", h_uni$dims[2], " (", h_uni$dims[3], " entries), ALL.MM ", nrow(all), " entries, columns with counts ", length(with_counts), ", rail ids ", length(ids))

    ## Every UNIQUE entry against the ALL entry in the same row and column
    setnames(all, "x", "x_all")
    uni[all, on = c("i", "j"), x_all := i.x_all]
    rm(all)
    gc()
    n_missing <- uni[, sum(is.na(x_all))]
    n_larger <- uni[!is.na(x_all), sum(x > x_all)]
    n_smaller <- uni[!is.na(x_all), sum(x < x_all)]
    n_zero <- uni[, sum(x == 0)]
    message("  UNIQUE entries without an ALL entry: ", n_missing, "; larger than ALL: ", n_larger, "; smaller: ", n_smaller, "; zero: ", n_zero)
    stopifnot(n_missing == 0, n_larger == 0)
    uni[, x_all := NULL]

    tot <- uni[, .(junctions = .N, reads = sum(as.numeric(x))), by = j]
    tot[, j := match(j, with_counts)]
    setorder(tot, j)
    uni[, j := match(j, with_counts)]

    dir_p <- file.path(dir_out, "release", "LIBD", "junctions", lo, p)
    dir.create(dir_p, recursive = TRUE, showWarnings = FALSE)
    f_new <- file.path(dir_p, paste0("LIBD.junctions.", p, ".UNIQUE.MM.gz"))
    f_tmp <- paste0(f_new, ".entries.tmp")
    f_hdr <- paste0(f_new, ".header.tmp")
    writeLines(c(h_uni$hdr[1:2], paste(h_uni$dims[1], length(ids), h_uni$dims[3], sep = "\t")), f_hdr)
    fwrite(uni, f_tmp, sep = "\t", col.names = FALSE)
    stopifnot(system(paste("cat", f_hdr, f_tmp, "| pigz -p 4 >", paste0(f_new, ".part"))) == 0)
    unlink(c(f_hdr, f_tmp))
    rm(uni)
    gc()

    h_new <- read_hdr(paste0(f_new, ".part"))
    back <- read_mm_entries(paste0(f_new, ".part"))
    tot2 <- back[, .(junctions = .N, reads = sum(as.numeric(x))), by = j]
    setorder(tot2, j)
    stopifnot(identical(h_new$hdr[1:2], h_uni$hdr[1:2]), h_new$dims[2] == length(ids), nrow(back) == h_uni$dims[3],
        identical(tot2$j, seq_along(ids)), all.equal(tot2$junctions, tot$junctions), all.equal(tot2$reads, tot$reads))
    file.rename(paste0(f_new, ".part"), f_new)
    message("  wrote ", f_new, " (", round(file.size(f_new) / 1e6), " MB)")
    rm(back)
    gc()

    data.table(
        project = p, rows = h_uni$dims[1], columns_published = h_uni$dims[2], columns_with_counts = length(with_counts),
        rail_ids = length(ids), entries = h_uni$dims[3], entries_without_all = n_missing,
        entries_larger_than_all = n_larger, entries_smaller_than_all = n_smaller, entries_zero = n_zero,
        size_mb = round(file.size(f_new) / 1e6)
    )
}))
fwrite(checks, file.path(dir_out, "checks_unique.tsv"), sep = "\t")
print(checks)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
