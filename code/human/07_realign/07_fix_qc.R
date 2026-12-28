## The published recount_qc of SRR6757165 (SRP133209) has the junction columns of its
## cut-off STAR junction file: junction_count, junction_coverage and
## junction_avg_coverage. Calculates them from the new junction files
## (04_patch_junctions.R), as code/mouse/07_fix_auc/03_fix_added_qc.R does in mouse.
## The other 35 samples must have their published values, calculated in the same way.
##
## Usage: srun -p katun --mem=4G Rscript 07_fix_qc.R
## Writes processed-data/human/07_realign/07_fix_qc: values.tsv and release (not in git)

library("data.table")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_out <- file.path(main, "processed-data/human/07_realign/07_fix_qc")
dir_jx <- file.path(main, "processed-data/human/07_realign/04_patch_junctions/release/human/data_sources/sra/junctions/09/SRP133209")
name <- "sra.recount_qc.SRP133209.MD.gz"
cols <- c("junction_count", "junction_coverage", "junction_avg_coverage")

lines <- readLines(gzfile(file.path(main, "processed-data/gencode_latest/22_get_recount_qc/human", name)))
m <- do.call(rbind, strsplit(paste0(lines, "\t."), "\t", fixed = TRUE))
m <- m[, -ncol(m)]
colnames(m) <- m[1, ]
m <- m[-1, , drop = FALSE]
stopifnot(all(cols %in% colnames(m)), nrow(m) == 36)

f <- function(x) file.path(dir_jx, paste0("sra.junctions.SRP133209.ALL.", x, ".gz"))
id <- fread(f("ID"))[[1]]
jx <- fread(cmd = sprintf(
    "zcat '%s' | awk '/^%%/ { next } !dims { dims = 1; next } { n[$2]++; s[$2] += $3 } END { for (j in n) printf \"%%d\\t%%d\\t%%.0f\\n\", j, n[j], s[j] }'", f("MM")
), header = FALSE, col.names = c("j", "n", "s"))
k <- match(match(m[, "rail_id"], id), jx$j)
stopifnot(!anyNA(k))
ours <- cbind(sprintf("%.0f", jx$n[k]), sprintf("%.0f", jx$s[k]), sprintf("%.12f", jx$s[k] / jx$n[k]))

i <- which(m[, "external_id"] == "SRR6757165")
pub <- m[, cols]
stopifnot(length(i) == 1, identical(unname(pub[-i, 1:2]), ours[-i, 1:2]), all(abs(as.numeric(pub[-i, 3]) - as.numeric(ours[-i, 3])) < 1e-6))
values <- data.table(project = "SRP133209", run = "SRR6757165", column = cols, published = pub[i, ], new = ours[i, ])
print(values)
new <- m
new[i, cols] <- ours[i, ]

f_new <- file.path(dir_out, "release/human/data_sources/sra/metadata/09/SRP133209", name)
dir.create(dirname(f_new), recursive = TRUE, showWarnings = FALSE)
con <- gzfile(f_new, "w")
writeLines(c(lines[1], apply(new, 1, paste, collapse = "\t")), con)
close(con)
stopifnot(identical(which(readLines(gzfile(f_new)) != lines), i + 1L))
fwrite(values, file.path(dir_out, "values.tsv"), sep = "\t")
