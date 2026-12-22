## Phase 2 of human_plan.md, fix 2: the ALL.MM junction files of
## BSP1_DLPFC, BSP2_DLPFC and BSP2_HIPPO (LIBD) have more columns than their
## ALL.ID files have rail ids (494, 500 and 452 columns, against 409, 420 and
## 406 rail ids), and only as many columns have counts. recount3::create_rse()
## takes column k of ALL.MM for the k-th rail id of ALL.ID, so most samples
## get another sample's junctions, or none. For BSP2, the k-th column with
## counts has the junction totals of the recount_qc of the k-th rail id, for
## all 794 metadata samples (04_bsp2_junctions.R).
##
## For each project, this:
## * checks that the number of columns with counts equals the number of rail
##   ids of ALL.ID
## * checks the junction totals (junctions and reads) of the k-th column with
##   counts against the recount_qc junction_count and junction_coverage of the
##   k-th rail id, for every rail id with metadata
## * writes a new ALL.MM with only the columns with counts (renumbered 1 to the
##   number of rail ids, in the same order), with the same 2 header lines and
##   entries in the same order; ALL.ID and ALL.RR stay as published
## * reads the new file back and checks it the way recount3::create_rse()
##   reads it: column k against the recount_qc of rail id k
##
## Uses the published files in processed-data/human/02_junctions/04_bsp2/published
## (BSP2, from 04_bsp2_junctions.R) and 08_bsp1/published (BSP1_DLPFC,
## 576 MB, downloaded on 2026-12-21 from
## https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/LIBD
## like the BSP2 files).
##
## Writes, to processed-data/human/02_junctions/08_bsp_fix_mm/:
## * release/LIBD/junctions/<lo>/<project>/LIBD.junctions.<project>.ALL.MM.gz
##   (not in git), in the recount3 layout
## * checks.tsv: one row per project with the results of the checks
##
## Run from this directory, on a compute node with 64 GB:
##   module load conda_R/4.6; Rscript 08_bsp_fix_mm.R

library("here")
library("data.table")
library("sessioninfo")

dir_out <- here("processed-data", "human", "02_junctions", "08_bsp_fix_mm")
projects <- c(
    BSP1_DLPFC = here("processed-data", "human", "02_junctions", "08_bsp1", "published"),
    BSP2_DLPFC = here("processed-data", "human", "02_junctions", "04_bsp2", "published"),
    BSP2_HIPPO = here("processed-data", "human", "02_junctions", "04_bsp2", "published")
)

read_mm_entries <- function(f) {
    fread(cmd = paste("zcat", f, "| grep -v '^%' | tail -n +2"), header = FALSE, col.names = c("i", "j", "x"))
}

## Junction totals of each column against the recount_qc of its rail id
check_qc <- function(tot, qc) {
    x <- merge(qc, tot, by = "rail_id", all.x = TRUE)
    x[, .(
        samples = .N,
        equal = sum(!is.na(junctions) & junctions == junction_count & reads == junction_coverage),
        empty = sum(is.na(junctions))
    )]
}

checks <- rbindlist(lapply(names(projects), function(p) {
    dir_in <- projects[[p]]
    lo <- substr(p, nchar(p) - 1, nchar(p))
    f_mm <- file.path(dir_in, paste0("LIBD.junctions.", p, ".ALL.MM.gz"))
    ids <- fread(file.path(dir_in, paste0("LIBD.junctions.", p, ".ALL.ID.gz")))$rail_id
    qc <- fread(file.path(dir_in, paste0("LIBD.recount_qc.", p, ".MD.gz")), select = c("rail_id", "junction_count", "junction_coverage"))

    hdr <- readLines(gzfile(f_mm), n = 3)
    stopifnot(grepl("^%", hdr[1:2]), !grepl("^%", hdr[3]))
    sep <- if (grepl("\t", hdr[3])) "\t" else " "
    dims <- as.numeric(strsplit(hdr[3], sep, fixed = TRUE)[[1]])
    mm <- read_mm_entries(f_mm)
    stopifnot(nrow(mm) == dims[3], max(mm$i) <= dims[1], max(mm$j) <= dims[2])

    with_counts <- sort(unique(mm$j))
    message(p, ": ALL.MM ", dims[1], " x ", dims[2], " (", dims[3], " entries), columns with counts ", length(with_counts), ", ALL.ID rail ids ", length(ids), ", recount_qc samples ", nrow(qc))
    stopifnot(length(with_counts) == length(ids))

    ## Old layout, as recount3 reads it, and the k-th column with counts
    tot <- mm[, .(junctions = .N, reads = sum(as.numeric(x))), by = j]
    old <- check_qc(tot[, .(rail_id = ids[j], junctions, reads)][!is.na(rail_id)], qc)
    mm[, j := match(j, with_counts)]
    tot_new <- mm[, .(junctions = .N, reads = sum(as.numeric(x))), by = j][, rail_id := ids[j]]
    new <- check_qc(tot_new[, .(rail_id, junctions, reads)], qc)
    message("  recount_qc samples with equal totals: published ", old$equal, " of ", old$samples, ", columns with counts ", new$equal, " of ", new$samples)
    stopifnot(new$equal == new$samples)

    ## New ALL.MM: same header lines, as many columns as rail ids
    dir_p <- file.path(dir_out, "release", "LIBD", "junctions", lo, p)
    dir.create(dir_p, recursive = TRUE, showWarnings = FALSE)
    f_new <- file.path(dir_p, paste0("LIBD.junctions.", p, ".ALL.MM.gz"))
    f_tmp <- paste0(f_new, ".entries.tmp")
    f_hdr <- paste0(f_new, ".header.tmp")
    writeLines(c(hdr[1:2], paste(dims[1], length(ids), dims[3], sep = sep)), f_hdr)
    fwrite(mm, f_tmp, sep = sep, col.names = FALSE)
    stopifnot(system(paste("cat", f_hdr, f_tmp, "| pigz -p 4 >", paste0(f_new, ".part"))) == 0)
    unlink(c(f_hdr, f_tmp))
    rm(mm)
    gc()

    ## Read it back as recount3 does: column k is rail id k
    hdr_new <- readLines(gzfile(paste0(f_new, ".part")), n = 3)
    mm2 <- read_mm_entries(paste0(f_new, ".part"))
    dims2 <- as.numeric(strsplit(hdr_new[3], sep, fixed = TRUE)[[1]])
    stopifnot(identical(hdr_new[1:2], hdr[1:2]), dims2[1] == dims[1], dims2[2] == length(ids), nrow(mm2) == dims[3], max(mm2$j) == length(ids))
    tot2 <- mm2[, .(junctions = .N, reads = sum(as.numeric(x))), by = j]
    back <- check_qc(tot2[, .(rail_id = ids[j], junctions, reads)], qc)
    stopifnot(back$equal == back$samples, sum(tot2$reads) == sum(tot$reads))
    file.rename(paste0(f_new, ".part"), f_new)
    message("  wrote ", f_new, " (", round(file.size(f_new) / 1e6), " MB); read back: ", back$equal, " of ", back$samples, " equal")
    rm(mm2)
    gc()

    data.table(
        project = p, rows = dims[1], columns_published = dims[2], columns_with_counts = length(with_counts),
        rail_ids = length(ids), entries = dims[3], qc_samples = nrow(qc),
        qc_equal_published = old$equal, qc_empty_published = old$empty,
        qc_equal_fixed = back$equal, rail_ids_without_qc = sum(!ids %in% qc$rail_id),
        size_mb = round(file.size(f_new) / 1e6)
    )
}))
fwrite(checks, file.path(dir_out, "checks.tsv"), sep = "\t")
print(checks)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
