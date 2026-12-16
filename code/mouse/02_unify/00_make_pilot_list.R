## Make a pilot list of projects for testing code/mouse/02_unify/01_unify.sh and
## code/mouse/03_sync/01_sync_to_recount3.sh on more projects before running all of
## them. It includes:
##
## * 2 control projects with IDs ending in 3 or 5 whose published counts are
##   correct (SRP071205 and DRP002705, see
##   https://github.com/LieberInstitute/recount3/tree/devel/data-raw/wrong_counts_projects).
##   The new counts should be identical to the published ones for all their
##   samples, which checks the whole approach, including the re-ordering to
##   the published rows.
## * Affected projects picked at random from 4 groups by number of samples,
##   from both tranches (project IDs ending in 3 or 5), to measure how the
##   time and memory grow with the number of samples.
## * ERP013315, a tranche 5 project with runs that were moved out of the
##   tranche 3 output directory in March 2020.
## * SRP159855 (2,290 samples), whose backups have fewer runs than samples in
##   recount3 (2,285), to test the excluded runs.
##
## The 2 largest projects (SRP150473 with 28,706 samples and ERP112843 with
## 6,614) are left out until we know how the resources grow.
##
## Run it after 00_make_project_lists.sh, from this directory:
##   Rscript 00_make_pilot_list.R
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("recount3") ## for the number of samples of each project
library("sessioninfo") ## for reproducibility information

## Define the output directory (made by 00_make_project_lists.sh)
dir_lists <- here("processed-data", "mouse", "02_unify", "00_make_project_lists")
stopifnot(file.exists(file.path(dir_lists, "projects_all.txt")))

## Affected projects and their number of samples
affected <- readLines(file.path(dir_lists, "projects_all.txt"))
proj <- as.data.frame(available_projects(organism = "mouse"))
proj <- proj[proj$project_home == "data_sources/sra", c("project", "n_samples")]
stopifnot(all(affected %in% proj$project))
proj$tranche <- substr(proj$project, nchar(proj$project), nchar(proj$project))

controls <- c("SRP071205", "DRP002705")
specific <- c("ERP013315", "SRP159855")
stopifnot(!any(controls %in% affected), all(specific %in% affected))

## Random affected projects by number of samples and tranche
groups <- data.frame(
    min = c(1, 11, 51, 201),
    max = c(10, 50, 200, 1000),
    n_per_tranche = c(5, 5, 4, 3)
)
pool <- proj[proj$project %in% setdiff(affected, specific), ]
set.seed(20261215)
random <- do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    do.call(rbind, lapply(c("3", "5"), function(tr) {
        x <- pool[pool$tranche == tr & pool$n_samples >= groups$min[i] & pool$n_samples <= groups$max[i], ]
        x[sample(nrow(x), groups$n_per_tranche[i]), ]
    }))
}))
random$reason <- "random"

pilot <- rbind(
    cbind(proj[match(controls, proj$project), ], reason = "control: correct published counts"),
    random[order(random$n_samples), ],
    cbind(proj[match(specific, proj$project), ], reason = c("runs moved from tranche 3", "runs missing from the backups"))
)
rownames(pilot) <- NULL
print(pilot)
message("Projects: ", nrow(pilot), ", samples: ", sum(pilot$n_samples))

## Controls first (to check the approach early), then by number of samples
writeLines(pilot$project, file.path(dir_lists, "projects_pilot.txt"))
write.table(
    pilot,
    file.path(dir_lists, "projects_pilot_info.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
