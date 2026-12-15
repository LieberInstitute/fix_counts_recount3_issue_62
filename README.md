# fix_counts_recount3_issue_62

Re-compute the gene and exon counts of the recount3 mouse projects affected by [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), where the published counts of some samples belong to other samples. The list of the 1,843 affected projects is at [`recount3/inst/extdata/wrong_counts_projects.csv`](https://github.com/LieberInstitute/recount3/blob/devel/inst/extdata/wrong_counts_projects.csv), and the recount3 documentation explains the issue at <https://rna.recount.bio/docs/raw-files.html#wrong-counts>.

The approach follows the suggestions from Chris Wilks: re-run the latest Monorail unifier ([recount-unify](https://github.com/langmead-lab/recount-unify)) with the latest annotation files, one project at a time, starting from the per-run [recount-pump](https://github.com/langmead-lab/recount-pump) outputs. Then re-order the rows of the new files to match the published recount3 files.

## JHPCE location

`/dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62`

The per-run recount-pump outputs are at `/dcs04/hansen/data/recount3/mouse_tranche_backups`, linked from [`raw-data`](raw-data).

## Steps

[`code/run_all.sh`](code/run_all.sh) submits all the steps as SLURM jobs on the `katun` partition.

* [`code/01_setup`](code/01_setup)
  * [`01_get_unify_image.sh`](code/01_setup/01_get_unify_image.sh): downloads the recount-unify 1.1.1 image (pinned by digest) and the `run_recount_unify.sh` runner from [monorail-external](https://github.com/langmead-lab/monorail-external) (pinned by commit).
  * [`02_get_unify_refs.sh`](code/01_setup/02_get_unify_refs.sh): downloads the GRCm38 reference files for the unifier with the official `get_unify_refs.sh`. The older copies at `/dcs04/hansen/data/recount3/monorail-external/grcm38_unify` predate unifier 1.0.4 and lack the files that unifier 1.1.0 needs.
* [`code/02_unify`](code/02_unify)
  * [`00_make_project_lists.sh`](code/02_unify/00_make_project_lists.sh): lists all the affected projects (`projects_all.txt`) and the test project SRP170963 (`projects_test.txt`).
  * [`01_unify.sh`](code/02_unify/01_unify.sh): SLURM array job with one project per task. It reads the samples from the recount3 metadata, links their recount-pump outputs on the node's local disk with the layout the unifier expects, runs the unifier (gene and exon sums only), and copies the results to `processed-data/02_unify/01_unify/<loworder>/<project>`.
* [`code/03_sync`](code/03_sync)
  * [`01_sync_to_recount3.R`](code/03_sync/01_sync_to_recount3.R): for each project, matches the new gene and exon sums (M023, ERCC and SIRV) to the rows, columns and header lines of the published recount3 files, checks that `recount3:::read_counts()` reads them, and compares them with the published counts. The output files are at `processed-data/03_sync/01_sync_to_recount3/<loworder>/<project>`.

## Test with SRP170963

We first ran the steps on SRP170963, the project reported in the issue (SLURM jobs 38287782 and 38287783, about 4 and 6 minutes on `katun`).

* recount3 lists 369 samples for SRP170963, but the published counts files have only 368: SRR8249435 is missing, so `recount3::create_rse()` currently fails for this project with `Invalid sample name: "SRR8249435"`.
* The backed-up `exon_bw_count` files of SRR8249435 are truncated: they stop in the middle of chrY (710,020 and 709,950 rows instead of 710,078). The unifier pastes the per-run files side by side without checking their lengths, so a truncated file shifts the counts of the samples that follow it from the row where the file ends. The unifier's own check against the BigWig files (`check_against_megadepth_resum.sh`) caught it on chrY. [`01_unify.sh`](code/02_unify/01_unify.sh) now checks every run's files first and leaves out runs with incomplete files, listing them in `excluded_runs.tsv`. A truncated per-run file is a likely cause of the wrong counts in the published files.
* With the other 368 samples, the unifier's checks passed, including the BigWig re-sum check.
* The new gene counts are identical to the published ones for all 368 samples on chr1, chr10 to chr15, and the unplaced contigs. They differ from chr16 onward (in alphabetical order: chr16 to chr19, chr2 to chr9, chrM, chrX and chrY), where the published totals are 1.5 to 40 times larger. ERCC and SIRV gene and exon counts are identical to the published ones.
* See `processed-data/03_sync/01_sync_to_recount3/63/SRP170963/comparison_summary.tsv` and `comparison_with_published.tsv`.

The 1,843 affected projects have 104,312 samples. SRP170963 used about 0.5 MB per sample on `/dcs07/lieber` (`02_unify` and `03_sync` outputs), so all projects should need roughly 55 to 150 GB. `df -h /dcs07/lieber/` showed 255 TB available on 2026-12-14.

## Open questions

* How to handle runs with incomplete `exon_bw_count` files, such as SRR8249435. Their BigWig files might let us re-compute their counts with megadepth, like Chris Wilks did for the 2022 human fix ([`recount-unify/rejoin/fix`](https://github.com/langmead-lab/recount-unify/tree/master/rejoin/fix)).
* Whether the junction files are affected (we skip junctions for now).

## Internal

* JHPCE permissions follow the `lieber_lcolladotor` group of `/dcs07/lieber/lcolladotor/recount3_LIBD001`.
* This repository follows the structure of [LieberInstitute/template_project](https://github.com/LieberInstitute/template_project).
