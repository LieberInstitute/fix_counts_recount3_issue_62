## Step 1.4 of human_plan.md: why 291 rail ids are used by both BSP2_DLPFC and
## BSP2_HIPPO for different samples (04_bsp2_junctions.R).
##
## Uses the recount_project metadata of the 2 projects (downloaded by
## 04_bsp2_junctions.R) and the BrainSeq Phase 2 phenotype table
## (BrainSeq_Phase2_phenotype_data_small_n900.csv, 50 KB, downloaded here from
## https://github.com/LieberInstitute/brainseq_phase2) to check:
## * whether the 2 samples of a shared rail id are from the same donor (BrNum)
## * whether they share the last 2 digits of their RNum
##
## Writes processed-data/human/02_junctions/04_bsp2/rail_ids.tsv: every shared
## rail id with its DLPFC and HIPPO RNum and BrNum.
##
## Run from this directory: module load conda_R/4.6; Rscript 05_bsp2_rail_ids.R

library("here")
library("data.table")
library("sessioninfo")

dir_in <- here("processed-data", "human", "02_junctions", "04_bsp2", "published")
dir_out <- here("processed-data", "human", "02_junctions", "04_bsp2")
f_pheno <- file.path(dir_in, "BrainSeq_Phase2_phenotype_data_small_n900.csv")
if (!file.exists(f_pheno)) {
    download.file("https://raw.githubusercontent.com/LieberInstitute/brainseq_phase2/master/BrainSeq_Phase2_phenotype_data_small_n900.csv", f_pheno)
}
pheno <- fread(f_pheno)

md <- rbindlist(lapply(c("BSP2_DLPFC", "BSP2_HIPPO"), function(p) {
    x <- fread(file.path(dir_in, paste0("LIBD.recount_project.", p, ".MD.gz")), select = c("rail_id", "external_id"))
    x[, project := p]
    x
}))
md <- merge(md, pheno[, .(external_id = RNum, BrNum, Region)], by = "external_id", all.x = TRUE)
stopifnot(!anyNA(md$BrNum))
md[, last2 := substr(external_id, nchar(external_id) - 1, nchar(external_id))]

w <- merge(md[project == "BSP2_DLPFC"], md[project == "BSP2_HIPPO"], by = "rail_id", suffixes = c("_dlpfc", "_hippo"))
fwrite(w[, .(rail_id, rnum_dlpfc = external_id_dlpfc, brnum_dlpfc = BrNum_dlpfc, rnum_hippo = external_id_hippo, brnum_hippo = BrNum_hippo)],
    file.path(dir_out, "rail_ids.tsv"), sep = "\t")
message("Rail ids used by both projects: ", nrow(w))
message("  from the same donor: ", w[, sum(BrNum_dlpfc == BrNum_hippo)])
message("  with RNums ending in the same 2 digits: ", w[, sum(last2_dlpfc == last2_hippo)])
d <- dcast(md, BrNum ~ project, value.var = "rail_id")
message("Donors with a sample of each region: ", d[!is.na(BSP2_DLPFC) & !is.na(BSP2_HIPPO), .N],
    ", with the same rail id: ", d[BSP2_DLPFC == BSP2_HIPPO, .N])
message("Rail ids of the RNums ending in 12, in each project:")
print(md[last2 == "12"][order(project, rail_id), .(rail_ids = paste(rail_id, collapse = ", ")), by = project])

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
