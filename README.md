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
  * [`01_unify.sh`](code/02_unify/01_unify.sh): SLURM array job with one project per task. It reads the samples from the recount3 metadata, links their recount-pump outputs on the node's local disk with the layout the unifier expects, runs the unifier (gene and exon sums only), and copies the results to `processed-data/02_unify/01_unify/<loworder>/<project>`. Runs whose per-run `exon_bw_count` files are incomplete get them rebuilt from their BigWig files with megadepth (see [Rebuilding counts from BigWig files](#rebuilding-counts-from-bigwig-files)); the job first checks on 2 complete runs of the project (`bigwig_controls.tsv`) that megadepth reproduces their files exactly, and stops otherwise. Rebuilt runs are listed in `rebuilt_runs.tsv` and their files kept in `rebuilt_from_bigwig/`. Runs that cannot be rebuilt (for example, with no BigWig files) are left out and listed in `excluded_runs.tsv`.
* [`code/03_sync`](code/03_sync)
  * [`01_sync_to_recount3.R`](code/03_sync/01_sync_to_recount3.R): for each project, matches the new gene and exon sums (M023, ERCC and SIRV) to the rows, columns and header lines of the published recount3 files, checks that `recount3:::read_counts()` reads them, and compares them with the published counts. Samples in the recount3 metadata that are missing from the published files (such as SRR8249435) are added back. Only the files whose counts changed are written, to `processed-data/03_sync/01_sync_to_recount3/release/`, which has the same layout as the recount3 release (see [Uploading to the recount3 mirrors](#uploading-to-the-recount3-mirrors)). The comparisons and the md5 sums of the written files (`release_files.tsv`) go to `processed-data/03_sync/01_sync_to_recount3/comparisons/<loworder>/<project>`.
  * [`02_release_manifest.sh`](code/03_sync/02_release_manifest.sh): collects the files written for all projects into `processed-data/03_sync/02_release_manifest/release_files.tsv` and `release_md5sums.txt`, and checks the md5 sums.

## Test with SRP170963

We ran the steps on SRP170963, the project reported in the issue. The latest run (SLURM jobs 38288716 and 38288717, about 4 and 2 minutes on `katun`) includes all 369 samples.

* recount3 lists 369 samples for SRP170963, but the published counts files have only 368: SRR8249435 is missing, so `recount3::create_rse()` currently fails for this project with `Invalid sample name: "SRR8249435"`.
* The backed-up `exon_bw_count` files of SRR8249435 are truncated: they stop in the middle of chrY (710,020 and 709,950 rows instead of 710,078), and its `bamcount_auc.tsv` is empty. The unifier pastes the per-run files side by side without checking their lengths, so a truncated file shifts the counts of the samples that follow it from the row where the file ends. The unifier's own check against the BigWig files (`check_against_megadepth_resum.sh`) caught it on chrY in our first attempt. A truncated per-run file is a likely cause of the wrong counts in the published files.
* The new gene counts are identical to the published ones for all 368 published samples on chr1, chr10 to chr15, and the unplaced contigs. They differ from chr16 onward (in alphabetical order: chr16 to chr19, chr2 to chr9, chrM, chrX and chrY), where the published totals are 1.5 to 40 times larger. ERCC and SIRV gene and exon counts are identical to the published ones.
* See `processed-data/03_sync/01_sync_to_recount3/comparisons/63/SRP170963/comparison_summary.tsv` and `comparison_with_published.tsv`.

### Rebuilding counts from BigWig files

The per-run `exon_bw_count` files are the coverage sums over the 710,078 disjoint exons in `exons.w_header.bed.gz` (same rows, same order), and the BigWig files have the same base-level coverage. So [`01_unify.sh`](code/02_unify/01_unify.sh) rebuilds incomplete per-run files with megadepth 1.2.0 (`--annotation exons.bed --op sum`, the same binary the unifier uses for its checks) and gives them to the unifier like any other run. Genes that overlap each other then get their counts from the unifier's `rejoin` step, exactly as for every other sample: each disjoint exon segment counts towards every gene it belongs to. This follows the approach of Chris Wilks for the 2022 human fix ([`recount-unify/rejoin/fix`](https://github.com/langmead-lab/recount-unify/tree/master/rejoin/fix)), but rebuilds the per-run input files instead of patching the final gene counts.

Checks on SRP170963:

* For 5 complete runs (including the deepest one) plus the 2 controls of the job (`bigwig_controls.tsv`), megadepth reproduces the original `exon_bw_count` files exactly: all 710,078 rows, for both `all` and `unique`.
* For SRR8249435, the rebuilt files match all 710,020 (`all`) and 709,950 (`unique`) complete rows of the truncated files exactly, and add the missing 58 and 128 rows at the end of chrY (`rebuilt_runs.tsv`). Its BigWig files cover all chromosomes. Its `bamcount_auc.tsv` was rebuilt from the BigWig AUCs and the exon sums totals, which equal the original values for complete runs.
* The unifier's checks passed with all 369 samples.
* The counts of the other 368 samples are identical to those of the earlier run without SRR8249435, for all 6 files.
* As an independent check of the gene counts, including overlapping genes, we summed megadepth's coverage over the disjoint exon segments of `disjoint2exons2genes.bed` into each of their genes, straight from the BigWig files. This matches the new gene sums for all 55,421 M023 genes for SRR8249435 and for a control run (SRR8249434). 6,811 disjoint segments are shared by more than one gene, involving 3,421 genes.
* `recount3::create_rse()` (recount3 1.22.0), pointed with `recount3_url` to a local copy of the recount3 layout with the new files, loads the project with all 369 samples for both genes (55,421 x 369) and exons (841,916 x 369). recount3 only offers the `gencode_v23` (M023) annotation for mouse.

### Uploading to the recount3 mirrors

`processed-data/03_sync/01_sync_to_recount3/release/` has the same layout as the recount3 release on AWS S3 (`s3://recount-opendata/recount3/release/`, which `http://duffel.rail.bio/recount3/` redirects to) and on IDIES, and only holds the files whose counts changed:

```
release/mouse/data_sources/sra/gene_sums/63/SRP170963/sra.gene_sums.SRP170963.{M023,ERCC,SIRV}.gz
release/mouse/data_sources/sra/exon_sums/63/SRP170963/sra.exon_sums.SRP170963.{M023,ERCC,SIRV}.gz
```

The file names, the 2 `##` header lines and the row order are the same as in the published files, so they replace them in place. The metadata files need no changes. `processed-data/03_sync/02_release_manifest/release_md5sums.txt` lists the md5 sums with paths relative to `release/`, so `md5sum -c release_md5sums.txt` works before and after the transfer, and `release_files.tsv` describes each file. The upload could then be, for example:

```bash
cd processed-data/03_sync/01_sync_to_recount3/release
aws s3 sync --dryrun . s3://recount-opendata/recount3/release/
rsync -av --dry-run ./ <IDIES host>:<recount3 path>/release/
```

For SRP170963, the 6 files take 50 MB. ERCC and SIRV files are included because SRR8249435 was added; in projects where only the M023 counts change, only the M023 files are written.

### Space

The 1,843 affected projects have 104,312 samples. SRP170963 used about 0.5 MB per sample on `/dcs07/lieber` (153 MB for `02_unify` and 51 MB for `03_sync`), so all projects should need roughly 55 to 150 GB. `df -h /dcs07/lieber/` showed 255 TB available on 2026-12-14.

## Open questions

* Runs without BigWig files cannot be rebuilt. For example, the backup folder of SRR8249377 (SRP170963) has no `all.bw` file; its `exon_bw_count` files are complete, so it does not need a rebuild. Such runs are left out and listed in `excluded_runs.tsv`, which would leave their projects unloadable by `create_rse()` (see `all_metadata_samples_present` in `comparison_summary.tsv`).
* Whether the junction files are affected (we skip junctions for now).

## Internal

* JHPCE permissions: `lieber_lcolladotor` and `recount3` have read, write and execute access (with inherited NFSv4 ACLs) to `/dcs07/lieber/lcolladotor/recount3_LIBD001`. After copying files in with `rsync -a`, `cp -p` or Cyberduck, re-run `bash /dcs07/lieber/lcolladotor/recount3_LIBD001/update_permissions.sh /dcs07/lieber/lcolladotor/recount3_LIBD001` from a compute node.
* This repository follows the structure of [LieberInstitute/template_project](https://github.com/LieberInstitute/template_project).
