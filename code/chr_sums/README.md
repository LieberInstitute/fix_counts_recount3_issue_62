# Sums by chromosome of the published counts

Do the published gene and exon sums of each sample have the values of its own
per-run file, in every chromosome? The errors that we found so far were shifts
between samples in a part of the rows (issue 62, tranche 4, and the end of chrY
in tranche 9), so they change the sum of a chromosome.

A published exon sum is the sum of its disjoint exons. So the sum of a sample
over all the published exons of a chromosome is the sum of its disjoint exons
(`*.all.exon_bw_count.zst`), each multiplied by the number of published exons that
contain it. The same is true for genes. `chr_sums.c` calculates both sums in one
pass over each file, and they must be identical.

1. `00_rows.{R,sh}`: the rows and weights that `chr_sums.c` needs.
2. `01_list_files.sh`: the files to check.
3. `02_published.sh`: sums of the published files, streamed from S3 (256 GB of mouse
   and 42 GB of human, only
   the sums and the rows of chrY are saved), and of our remade files.
4. `03_per_run.sh`: the expected sums, from the per-run files at JHPCE.
5. `04_compare.R`: compares them.
6. `05_human_tables.sh` and `06_compare_tables.R`: the same check for the 2020
   unifier tables, which the human SRA exon files were made from.

7. `07_mouse_chrY.R`: the exons with errors in the mouse projects that were not
   remade yet.
8. `08_fix_sizes.sh`: sizes of the published files of the projects to remake.

9. `09_download.sh`: downloads them (50.4 GB).
10. `10_row_maps.R`: the disjoint exons of each row of the published files.
11. `11_list_projects.sh` and `11_remake.sh` (`remake.c`): make the files of human
    tranches 4 and 9 and mouse tranche 8 again from the per-run files, in the
    format of the published ones, and list every change.
12. `12_check_remake.R`: checks that only the rows with errors changed, and compares
    the new files with the counts that the pilot made from the BigWig files.

The new files are in `processed-data/chr_sums/11_remake/release`. For tranche 4, they
replace the ones of `code/human/05_fix_exons`, which are wrong.

   `13_unmatched.R` explains the human samples that `06_compare_tables.R` could not match.

The set `published_genes` has the published gene files of the human projects. `14_check_bigwig.sh` compares the BigWig file of the only sample with wrong gene sums with its per-run file.

`15_download_genes.sh`, `16_gene_maps.R` and `17_remake_genes.sh` remake the gene files of its project.

The results are in [`CHECKS.md`](../../CHECKS.md), `human_plan.md` and `code/mouse/README.md`.

On the files of the pilot of `gencode_latest_counts_plan.md` (set `pilot`), this
finds the known errors and nothing else.
