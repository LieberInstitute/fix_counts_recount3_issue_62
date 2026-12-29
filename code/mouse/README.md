# Mouse

Re-compute the gene and exon counts of the recount3 mouse projects affected by [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), where the published counts of some samples belong to other samples. The list of the 1,843 affected projects is at [`wrong_counts_projects.csv`](https://github.com/LieberInstitute/recount3/blob/b0c443f/inst/extdata/wrong_counts_projects.csv), and the recount3 documentation explains the issue at <https://rna.recount.bio/docs/raw-files.html#wrong-counts>.

The approach follows the suggestions from Chris Wilks: re-run the latest Monorail unifier ([recount-unify](https://github.com/langmead-lab/recount-unify)) with the latest annotation files, one project at a time, starting from the per-run [recount-pump](https://github.com/langmead-lab/recount-pump) outputs. Then re-order the rows of the new files to match the published recount3 files.

The per-run recount-pump outputs are at `/dcs04/hansen/data/recount3/mouse_tranche_backups`, linked from [`raw-data`](../../raw-data).

## Steps

[`code/mouse/run_all.sh`](run_all.sh) submits all the steps as SLURM jobs on the `katun` partition.

* [`code/mouse/01_setup`](01_setup)
  * [`01_get_unify_image.sh`](01_setup/01_get_unify_image.sh): downloads the recount-unify 1.1.1 image (pinned by digest) and the `run_recount_unify.sh` runner from [monorail-external](https://github.com/langmead-lab/monorail-external) (pinned by commit).
  * [`02_get_unify_refs.sh`](01_setup/02_get_unify_refs.sh): downloads the GRCm38 reference files for the unifier with the official `get_unify_refs.sh`. The older copies at `/dcs04/hansen/data/recount3/monorail-external/grcm38_unify` predate unifier 1.0.4 and lack the files that unifier 1.1.0 needs.
* [`code/mouse/02_unify`](02_unify)
  * [`00_make_project_lists.sh`](02_unify/00_make_project_lists.sh): lists all the affected projects (`projects_all.txt`) and the test project SRP170963 (`projects_test.txt`). `projects_main.txt` has all of them but SRP150473 (28,650 samples), which is in `projects_large.txt` and runs last with more memory.
  * [`00_make_pilot_list.R`](02_unify/00_make_pilot_list.R): lists 38 projects (6,429 samples) for a pilot run (`projects_pilot.txt`, described in `projects_pilot_info.tsv`): 2 control projects whose published counts are correct (SRP071205 and DRP002705), 34 affected projects picked at random from both tranches and 4 groups by number of samples (up to 804), ERP013315 (runs moved from tranche 3) and SRP159855 (2,290 samples, runs missing from the backups). See [Pilot run](#pilot-run).
  * [`01_unify.sh`](02_unify/01_unify.sh): SLURM array job with one project per task. It reads the samples from the recount3 metadata, links their recount-pump outputs on the node's local disk with the layout the unifier expects, runs the unifier (gene and exon sums only), and copies the results to `processed-data/mouse/02_unify/01_unify/<loworder>/<project>`. Runs whose per-run `exon_bw_count` files are incomplete get them rebuilt from their BigWig files with megadepth (see [Rebuilding counts from BigWig files](#rebuilding-counts-from-bigwig-files)); the job first checks on 2 complete runs of the project (`bigwig_controls.tsv`) that megadepth reproduces their files exactly, and stops otherwise. Rebuilt runs are listed in `rebuilt_runs.tsv` and their files kept in `rebuilt_from_bigwig/`. Runs that cannot be rebuilt (for example, with no BigWig files) are left out and listed in `excluded_runs.tsv`. The BigWig controls only run if some run needs a rebuild. BigWig files store coverage as 32-bit floats, which hold whole numbers exactly only up to 16,777,216, so megadepth can be 1 off for exons with larger sums: for example, exon 137,147 of ERR590405 (ERP006823) sums to 2,000,495,443 in its `exon_bw_count` file and 2,000,495,442 from its BigWig file. The unifier compares each run's total with megadepth's and fails on such runs; the job then checks that every differing exon is above 16,777,216 and within float rounding, lists those exons in `float_rounding_rows.tsv`, and keeps the unifier's output. The runs of SRP067005 and SRP151005 are backed up in 2 tranches (`sra_mouse_v1_4` and `sra_mouse_v1_5`); a run with several backup folders is used only if its `exon_bw_count` and `bamcount_auc.tsv` files are identical in all of them (they are for all 10 runs), and is listed in `duplicate_backups.tsv`. With `WITH_JUNCTIONS=1`, the job also runs the unifier's junction step and writes to `processed-data/mouse/05_junctions/01_unify_junctions/<loworder>/<project>` instead (see [Exon-exon junctions](#exon-exon-junctions)); then STAR junction lines glued to the start of the next line (15 fields) are split again, and listed in `repaired_sjout.tsv`. With `REALIGNED=1`, runs realigned by `code/mouse/06_realign/04_realign_runs.sh` are used instead of their backups (`realigned_runs.tsv`; see [Realigning runs with incomplete per-run files](#realigning-runs-with-incomplete-per-run-files)). With `ONLY_RUNS`, only those runs of the project are unified, into `<output directory>_only_<runs>`.
* [`code/mouse/03_sync`](03_sync)
  * [`01_sync_to_recount3.R`](03_sync/01_sync_to_recount3.R): for each project, matches the new gene and exon sums (M023, ERCC and SIRV) to the rows, columns and header lines of the published recount3 files, gives Qser1 the gene counts of BX908741.1 like the original unifier did (see [Qser1 and BX908741.1](#qser1-and-bx9087411)), checks that `recount3:::read_counts()` reads them, and compares them with the published counts. Samples in the recount3 metadata that are missing from the published files (such as SRR8249435) are added back. Only the files whose counts changed are written, to `processed-data/mouse/03_sync/01_sync_to_recount3/release/`, which has the same layout as the recount3 release (see [Uploading to the recount3 mirrors](#uploading-to-the-recount3-mirrors)). All 6 files of each project go to `processed-data/mouse/03_sync/01_sync_to_recount3/complete/`, with the same layout: the new files, plus byte-for-byte copies of the published files whose counts did not change. The comparisons and the md5 sums of the written files (`release_files.tsv`) go to `processed-data/mouse/03_sync/01_sync_to_recount3/comparisons/<loworder>/<project>`.
  * [`02_release_manifest.sh`](03_sync/02_release_manifest.sh): collects the files written for all projects, including the junction files from `code/mouse/05_junctions`, into `processed-data/mouse/03_sync/02_release_manifest/release_files.tsv` and `release_md5sums.txt`, lists all the files in `complete/` in `complete_md5sums.txt`, and checks the md5 sums of both folders.
  * [`03_final_check.sh`](03_sync/03_final_check.sh): checks the results of all projects (see [Full run](#full-run)).
* [`code/mouse/05_junctions`](05_junctions)
  * [`00_make_project_list.sh`](05_junctions/00_make_project_list.sh): lists the 28 projects whose junction files are missing samples that have junctions (`projects_junctions.txt`, from `code/mouse/04_explore/02_junction_samples.sh`). `01_unify.sh` runs on them with `WITH_JUNCTIONS=1`.
  * [`01_sync_junctions.R`](05_junctions/01_sync_junctions.R): for each of them, gives the unifier's junction files (`ALL.ID`, `ALL.RR` and `ALL.MM`) the recount3 `rail_id`s and sorts their columns by them, checks that every published junction has the same `ALL.RR` line, in the same order, that every count of the published samples is the same, and that each added sample has as many junctions as its STAR file, and writes the 3 files to `release/` and `complete/` (md5 sums in `release_files_junctions.tsv`). Published samples whose STAR junction file was cut off and that were realigned are "replaced": see [Cut-off STAR junction files](#cut-off-star-junction-files).
  * [`02_scan_sjout.sh`](05_junctions/02_scan_sjout.sh) and [`03_check_sjout_ends.sh`](05_junctions/03_check_sjout_ends.sh): scan every STAR junction file of the backups for malformed lines and files that end early.
  * [`04_patch_junctions.R`](05_junctions/04_patch_junctions.R): replaces the junction counts of one sample in the published files of a project too large to remake (SRP150473).
* [`code/mouse/06_realign`](06_realign): realigns runs with recount-pump (see [Realigning runs with incomplete per-run files](#realigning-runs-with-incomplete-per-run-files)).
  * [`01_test_pump_controls.sh`](06_realign/01_test_pump_controls.sh) and [`02_compare_pump_controls.sh`](06_realign/02_compare_pump_controls.sh): test on 2 complete runs that recount-pump reproduces the 2020 outputs.
  * [`03_list_runs.sh`](06_realign/03_list_runs.sh) and [`08_list_cut_sjout.sh`](06_realign/08_list_cut_sjout.sh): list the runs to realign.
  * [`04_realign_runs.sh`](06_realign/04_realign_runs.sh): realigns them (`RUNS_FILE` picks the list), with the reference sequences of [`07_get_refseq.sh`](06_realign/07_get_refseq.sh) for reference-compressed `.sra` files.
  * [`05_check_realigned.sh`](06_realign/05_check_realigned.sh): compares the realigned files with the 2020 ones.
  * [`06_reunify.sh`](06_realign/06_reunify.sh): moves the earlier outputs of the projects aside and runs `01_unify.sh` (with `REALIGNED=1`) and the syncs again (with `JUNCTIONS_ONLY=1`, only the junction files).

The files to upload are in the release folder with those of the other fixes: see [`release/README.md`](../../release/README.md).

## Test with SRP170963

We ran the steps on SRP170963, the project reported in the issue. The latest run (SLURM jobs 38288716 and 38288717, about 4 and 2 minutes on `katun`) includes all 369 samples.

* recount3 lists 369 samples for SRP170963, but the published counts files have only 368: SRR8249435 is missing, so `recount3::create_rse()` currently fails for this project with `Invalid sample name: "SRR8249435"`.
* The backed-up `exon_bw_count` files of SRR8249435 are truncated: they stop in the middle of chrY (710,020 and 709,950 rows instead of 710,078), and its `bamcount_auc.tsv` is empty. The unifier pastes the per-run files side by side without checking their lengths, so a truncated file shifts the counts of the samples that follow it from the row where the file ends. The unifier's own check against the BigWig files (`check_against_megadepth_resum.sh`) caught it on chrY in our first attempt. A truncated per-run file is a likely cause of the wrong counts in the published files.
* The new gene counts are identical to the published ones for all 368 published samples on chr1, chr10 to chr15, and the unplaced contigs. They differ from chr16 onward (in alphabetical order: chr16 to chr19, chr2 to chr9, chrM, chrX and chrY), where the published totals are 1.5 to 40 times larger. ERCC and SIRV gene and exon counts are identical to the published ones.
* See `processed-data/mouse/03_sync/01_sync_to_recount3/comparisons/63/SRP170963/comparison_summary.tsv` and `comparison_with_published.tsv`.

### Rebuilding counts from BigWig files

The per-run `exon_bw_count` files are the coverage sums over the 710,078 disjoint exons in `exons.w_header.bed.gz` (same rows, same order), and the BigWig files have the same base-level coverage. So [`01_unify.sh`](02_unify/01_unify.sh) rebuilds incomplete per-run files with megadepth 1.2.0 (`--annotation exons.bed --op sum`, the same binary the unifier uses for its checks) and gives them to the unifier like any other run. Genes that overlap each other then get their counts from the unifier's `rejoin` step, exactly as for every other sample: each disjoint exon segment counts towards every gene it belongs to. This follows the approach of Chris Wilks for the 2022 human fix ([`recount-unify/rejoin/fix`](https://github.com/langmead-lab/recount-unify/tree/master/rejoin/fix)), but rebuilds the per-run input files instead of patching the final gene counts.

Checks on SRP170963:

* For 5 complete runs (including the deepest one) plus the 2 controls of the job (`bigwig_controls.tsv`), megadepth reproduces the original `exon_bw_count` files exactly: all 710,078 rows, for both `all` and `unique`.
* For SRR8249435, the rebuilt files match all 710,020 (`all`) and 709,950 (`unique`) complete rows of the truncated files exactly, and add the missing 58 and 128 rows at the end of chrY (`rebuilt_runs.tsv`). Its BigWig files cover all chromosomes. Its `bamcount_auc.tsv` was rebuilt from the BigWig AUCs and the exon sums totals, which equal the original values for complete runs.
* The unifier's checks passed with all 369 samples.
* The counts of the other 368 samples are identical to those of the earlier run without SRR8249435, for all 6 files.
* As an independent check of the gene counts, including overlapping genes, we summed megadepth's coverage over the disjoint exon segments of `disjoint2exons2genes.bed` into each of their genes, straight from the BigWig files. This matches the new gene sums for all 55,421 M023 genes for SRR8249435 and for a control run (SRR8249434). 6,811 disjoint segments are shared by more than one gene, involving 3,421 genes.
* `recount3::create_rse()` (recount3 1.22.0), pointed with `recount3_url` to a local copy of the recount3 layout with the new files, loads the project with all 369 samples for both genes (55,421 x 369) and exons (841,916 x 369). recount3 only offers the `gencode_v23` (M023) annotation for mouse.

### Uploading to the recount3 mirrors

`processed-data/mouse/03_sync/01_sync_to_recount3/release/` has the same layout as the recount3 release on AWS S3 (`s3://recount-opendata/recount3/release/`, which `http://duffel.rail.bio/recount3/` redirects to) and on IDIES, and only holds the files whose counts changed:

```
release/mouse/data_sources/sra/gene_sums/63/SRP170963/sra.gene_sums.SRP170963.{M023,ERCC,SIRV}.gz
release/mouse/data_sources/sra/exon_sums/63/SRP170963/sra.exon_sums.SRP170963.{M023,ERCC,SIRV}.gz
release/mouse/data_sources/sra/junctions/63/SRP170963/sra.junctions.SRP170963.ALL.{ID,RR,MM}.gz
```

The junction files are only there for the 33 projects of `code/mouse/05_junctions` and `code/mouse/06_realign/08_list_cut_sjout.sh`. recount3 does not publish the `UNIQUE` junction files for mouse, so they are not written.

The file names, the 2 `##` header lines and the row order are the same as in the published files, so they replace them in place. The metadata files need no changes. `processed-data/mouse/03_sync/02_release_manifest/release_md5sums.txt` lists the md5 sums with paths relative to `release/`, so `md5sum -c release_md5sums.txt` works before and after the transfer, and `release_files.tsv` describes each file. The upload could then be, for example:

```bash
cd processed-data/mouse/03_sync/01_sync_to_recount3/release
aws s3 sync --dryrun . s3://recount-opendata/recount3/release/
rsync -av --dry-run ./ <IDIES host>:<recount3 path>/release/
```

`processed-data/mouse/03_sync/01_sync_to_recount3/complete/` has the same layout and all 6 files (gene and exon sums for M023, ERCC and SIRV) of every affected project, plus the 3 new junction files of 33 projects (see [Full run](#full-run)): copies of the files in `release/`, plus copies of the published files whose counts did not change, as downloaded from the recount3 mirror. So JHPCE has the correct version of every counts file of the affected projects in one place, and `complete_md5sums.txt` lists them. The copies of unchanged files have the same md5 sums as the files on the mirrors. Uploads should still come from `release/`, which only has the changed files, so that the unchanged files on the mirrors are not touched and users' caches don't download them again.

For SRP170963, the 6 files take 50 MB. ERCC and SIRV files are included because SRR8249435 was added; in projects where only the M023 counts change, only the M023 files are written.

### Space

The 1,843 affected projects have 104,294 samples in their recount3 metadata (`recount3::available_projects()` lists 104,312: see [Exon-exon junctions](#exon-exon-junctions)). The pilot and SRP170963 (6,798 samples) used 5.7 GB for `02_unify` and 4.4 GB for `03_sync` (half in `release/`, half in `complete/`), about 1.5 MB per sample, so all projects should need roughly 160 GB. `df -h /dcs07/lieber/` showed 255 TB available on 2026-12-14.

## Pilot run

Before running all projects, we run the pilot list to check the approach on the 2 control projects (their new counts should be identical to the published ones) and to measure how the time and memory grow with the number of samples. From the `code` directory on a JHPCE login node, with the logs in `logs/pilot` so they don't replace those of the SRP170963 test:

```bash
cd 02_unify
mkdir -p logs/pilot
id_unify=$(sbatch --parsable --array=1-38%1 -o logs/pilot/01_unify.%a.txt -e logs/pilot/01_unify.%a.txt \
    --export=ALL,PROJECTS_FILE=projects_pilot.txt 01_unify.sh)
cd ../03_sync
mkdir -p logs/pilot
sbatch --array=1-38%1 -o logs/pilot/01_sync_to_recount3.%a.txt -e logs/pilot/01_sync_to_recount3.%a.txt \
    --export=ALL,PROJECTS_FILE=projects_pilot.txt --dependency=aftercorr:${id_unify} 01_sync_to_recount3.sh
```

### Pilot results

The pilot ran on 2026-12-15 (SLURM jobs 38293209 and 38293210, logs in `code/mouse/02_unify/logs/pilot` and `code/mouse/03_sync/logs/pilot`). We re-ran the sync step after adding the Qser1 rule (`logs/pilot_resync`), the `complete/` folder (`logs/pilot_complete`) and the processing in blocks of rows (`logs/pilot_stream`). Each re-run gave the same comparisons and the same counts. The per-project results are in `processed-data/mouse/03_sync/01_sync_to_recount3/comparisons/<loworder>/<project>`.

* All 38 projects finished, with no runs excluded.
* The 2 control projects (SRP071205 and DRP002705) have the same counts as the published files in all 6 files, so nothing was written to `release/` for them.
* In all 36 affected projects, the M023 gene and exon counts changed. The ERCC and SIRV counts are the same as the published ones in every project.
  * Every sample changed in 33 projects. In the other 3, 4 of 83 samples changed in SRP107205, 42 of 146 in SRP154905, and 2,276 of 2,290 in SRP159855.
  * The changed samples have different counts for thousands of genes: the median per project ranges from 4,268 to 23,149 of the 55,421 genes.
  * As in SRP170963, the published counts are correct up to some chromosome (in alphabetical order) and wrong from there on. Where the wrong counts start depends on the project: for example chr16 in SRP001983, and chr5 in SRP107205 and SRP063455.
* Only 2 projects had runs with incomplete `exon_bw_count` files, rebuilt from their BigWig files: SRP150783 (1 run, SRR7358614, which was missing from the published files and was added back) and SRP159855 (5 runs). So in the other 34 projects, the wrong counts don't come from a truncated file of their own runs. A possible explanation is that the 2020 unifier pasted the per-run files of many projects together, so that a truncated file in one project shifted the counts of the runs that came after it in other projects. We have not confirmed this.
* Time and memory: the unifier took 42 seconds to 17 minutes per project (SRP159855, with 2,290 samples, took the longest) and used at most 1.6 GB of memory. All 38 projects took about 100 minutes for `01_unify.sh` and 50 minutes for `01_sync_to_recount3.R`, one at a time. The first version of `01_sync_to_recount3.R` read whole files into memory and used 44 GB for SRP159855, which would not work for SRP150473 (28,650 samples) or ERP112843 (6,614 samples). It now reads the published and new files in blocks of rows (about 5e7 counts at a time): SRP159855 used 4.0 GB in the same time (12 minutes), and no pilot project used more than 5.5 GB.

## Qser1 and BX908741.1

The new gene counts reproduce the published ones exactly for the 2 control projects, except for one gene: Qser1 (`ENSMUSG00000074994.5`) in 4 of the 16 samples of SRP071205, where the new counts were 69 to 116 bases smaller (about 0.02%). The exon counts were identical. We traced this to a bug in the unifier used for the original recount3 release in 2020:

* Qser1 and BX908741.1 (`ENSMUSG00000118575.1`) have the same coordinates (chr2:104754795-104816760) and strand. They are the only 2 of the 55,421 M023 genes that share their coordinates.
* BX908741.1 has the 13 disjoint exon segments of Qser1 plus one more, chr2:104794503-104794657 (154 bp), in `disjoint2exons2genes.bed`.
* The 2020 unifier gave Qser1 the counts of BX908741.1: they are identical in every sample of the published files of SRP071205 and SRP170963. Unifier 1.1.1 only adds up the 13 segments of Qser1. For the 4 samples of SRP071205, the coverage of the extra segment in the BigWig files (89, 69, 116 and 69 bases) equals the differences, and it is 0 in the other 12 samples.
* The reference files (`disjoint2exons2genes.bed`, `disjoint2exons2genes.rejoin_genes.bed`, `disjoint2exons.bed`, `blank_exon_sums` and `annotated_junctions.tsv.gz`) are identical between the June 2020 copies at `/dcs04/hansen/data/recount3/monorail-external/grcm38_unify` and the ones we use, so the difference comes from the unifier code.

Since all the other recount3 mouse projects have the Qser1 counts of the 2020 unifier, [`01_sync_to_recount3.R`](03_sync/01_sync_to_recount3.R) keeps that behavior and sets the Qser1 counts to those of BX908741.1, so that the counts of all projects can be compared. It writes the number of samples where this changed the counts to `qser1_rule.tsv` in each project's comparisons directory. Users who need the Qser1 counts without the extra segment can subtract the coverage of chr2:104794503-104794657 from the BigWig files.

## Exon-exon junctions

Our runs of the unifier only make the gene and exon sums, not the junction files. For SRP170963, the published junction counts (`ALL`) are identical to the per-run STAR junction files in the backups (`sjout.zst`, unique plus multi-mapping reads) for 368 of its 369 samples. The junction files are merged by junction coordinates, not pasted side by side, so a truncated per-run file cannot shift the junction counts of other samples. However, SRR8249435 is missing from the junction files, although its STAR file has 13,199 junctions, so `recount3::create_rse(type = "jxn")` gives it counts of 0. 4 other samples of SRP170963 are missing from the junction files because their STAR files have no junctions, which is expected (see [recount3 issue 34](https://github.com/LieberInstitute/recount3/issues/34)).

[`code/mouse/04_explore/02_junction_samples.sh`](04_explore/02_junction_samples.sh) checks this for all 1,843 projects: for each sample in the recount3 metadata that is missing from the junction ID file, whether its STAR junction file has junctions. [`02_junction_samples_combine.sh`](04_explore/02_junction_samples_combine.sh) collects the results into `processed-data/mouse/04_explore/02_junction_samples/summary.tsv` (one row per project) and `missing_samples.tsv` (one row per missing sample). The unifier's junction step remakes the junction files, but the `ids.tsv` files written by [`01_unify.sh`](02_unify/01_unify.sh) have different `rail_id`s (for example 829440 instead of 12189760 for SRR8249400), which does not matter for the gene and exon sums since they use the run names. [`code/mouse/05_junctions/01_sync_junctions.R`](05_junctions/01_sync_junctions.R) swaps them for the recount3 ones.

For SRP170963, unifier 1.1.1's junction step reproduces the published `ALL` files exactly: all 201,097 published junctions have the same `ALL.RR` line (coordinates, motifs and annotation), in the same order, and all 364 published samples have the same counts. SRR8249435 is added with its 13,199 junctions, 466 of which no other sample has and become new rows. The entries of the published and the unifier's `ALL.MM` files are sorted by junction, but not by sample within a junction, so the new file keeps the unifier's entry order. The unifier took 12 minutes and 3 GB of memory, and the sync 16 seconds and 1 GB.

Results for the 1,843 projects (104,294 samples in the recount3 metadata):

* 767 samples are missing from the junction ID files. 729 of them have no junctions in their STAR files, which is expected.
* 38 samples in 28 projects have junctions in their STAR files (from 1,629 to 191,251 junctions) but are missing from the junction files. Most of these projects miss 1 sample; SRP126053 misses 4, ERP017365, SRP113763 and SRP216863 miss 3, and SRP192713 misses 2.
* These are the same samples that `recount3::available_projects()` leaves out of its sample counts: for each of the 28 projects, it lists exactly as many fewer samples as are missing from the junction files. So they are probably also missing from the published gene and exon files, as SRR8249435 (SRP170963) and SRR7358614 (SRP150783) are, and our runs add them back.
* SRP150473 is the exception the other way: `available_projects()` lists 28,706 samples, while its metadata and its published files both have 28,650. The number in `available_projects()` seems to be out of date.
* Once the new files are uploaded, the sample counts of these 29 projects in the recount3 project list should be updated.

### Cut-off STAR junction files

[`02_scan_sjout.sh`](05_junctions/02_scan_sjout.sh) read the STAR junction files of all the finished runs in the backups: 104,304 files in 1,843 projects. All decompress fully and 729 are empty. 6 end with a malformed line, glued to part of a line that is missing. [`03_check_sjout_ends.sh`](05_junctions/03_check_sjout_ends.sh) checked the 7,728 files that end before the unplaced contigs against the run's `bamcount_jx.tsv.zst` (one line per junction read): 7 files end early, with more than 100 reads with junctions in later chromosomes (28,044 for SRR985899, whose file has 1 line). The other files have at most a few reads after their last chromosome, as expected from STAR's filters. So the published junction counts of these 7 samples are incomplete:

| Project | Sample | Published junctions | Realigned STAR file |
|---|---|---|---|
| SRP029933 | SRR985899 | 1 | 16,217 |
| SRP118713 | SRR6061526 | 69,511 | 132,506 |
| SRP126833 | SRR6378535 | 6,135 | 164,389 |
| SRP150473 | SRR7319229 | 21,191 | 64,686 |
| SRP165933 | SRR8066677 | 0 (missing) | 120,981 |
| SRP200633 | SRR9209733 | 64,611 | 159,142 |
| SRP201993 | SRR9331755 | 80,034 | 98,656 |

The glued last lines also gave 2 junctions a bogus published count: a coordinate pasted into the count column. chr1:133294088-133294562 (+) of SRR6378535 has a published count of 133,294,088 instead of 27, and chr6:51464212-51464427 (-) of SRR7319229 one of 51,464,263 instead of 51.

All 7 were realigned (SRR8066677 with the 29 runs below). Their `exon_bw_count`, `bamcount_auc.tsv` and `bamcount_frag.tsv` files are identical to (or match line for line) the 2020 ones, and every line of their 2020 STAR files is in the realigned ones except the glued last line, so only their junction counts change. [`01_sync_junctions.R`](05_junctions/01_sync_junctions.R) treats them as replaced samples: every published count of the sample has to be in the new files, all but at most 1 (the glued line) with the same value, the sample has as many junctions as its realigned STAR file, and every other published sample keeps its counts. The 5 projects other than SRP150473 and SRP165933 were redone with `06_reunify.sh` and `JUNCTIONS_ONLY=1`.

SRP150473 has 28,613 samples in its junction files and an `ALL.MM` file of 3.9 GB, too large to remake. [`04_patch_junctions.R`](05_junctions/04_patch_junctions.R) streams the published files and only replaces the counts of SRR7319229, from a unify of that run alone (`ONLY_RUNS`), with the same checks; on SRP200633 it gives the same files as `01_sync_junctions.R` (identical `ALL.ID` and `ALL.RR`, the same `ALL.MM` entries in another order within rows). The other 28,612 samples keep all their 960,014,779 entries. Its 37 other recount3 samples are missing from its junction files because their STAR files are empty.

## Realigning runs with incomplete per-run files

29 samples in 20 projects cannot be unified from the backups: their per-run `exon_bw_count` files are truncated, and their BigWig files do not reproduce the rows those files have (for example, the BigWig header of ERR1512979 in ERP016305 was never finished, and its copies on S3 and IDIES are identical to the backup). They are listed in the `excluded_runs.tsv` files of `02_unify/01_unify.sh`, and they are the same samples that are missing from the published gene, exon and junction files. All 29 are still in SRA (24 GB in total), so they could be realigned with recount-pump, the per-run step of recount3.

The 2020 mouse runs were aligned on 2020-02-20 and 21 (STAR 2.7.3a, prefetch 2.9.1), before the recount-rs5 1.0.3 image of 2020-02-24. [`code/mouse/06_realign/01_test_pump_controls.sh`](06_realign/01_test_pump_controls.sh) tests whether the recount-rs5 1.0.2 image and the GRCm38 references for recount-pump, both at JHPCE in `/dcs04/hansen/data/recount3`, reproduce the 2020 outputs of 2 complete runs: SRR6691420 (SRP132493, single-end) and SRR6340820 (SRP126053, paired-end). The image's own download (prefetch 2.9.1) no longer works, since it cannot verify NCBI's current TLS certificate, so the `.sra` files are downloaded with curl from SRA's public AWS bucket, and the reads are extracted inside the image with its own `parallel-fastq-dump`, with the same options as its download script, and given to it as local input.

[`02_compare_pump_controls.sh`](06_realign/02_compare_pump_controls.sh) compares the outputs with the backups (`processed-data/mouse/06_realign/02_compare_pump_controls/comparison.tsv`). For both runs, all the files that the unifier uses for the counts are identical: `all.exon_bw_count`, `unique.exon_bw_count`, `sjout`, `bamcount_auc.tsv` and `bamcount_frag.tsv`. So are the BigWig files, the featureCounts outputs and 14 other files, and STAR ran with the same options as in 2020 (`--runThreadN 8`). The only differences are in files the counts do not use: file paths in the featureCounts summaries and in the STAR command line saved in `Chimeric.out.*`, Salmon's estimates (which vary between multi-threaded runs), and the random sample of unmapped reads that recount-pump keeps.

So [`04_realign_runs.sh`](06_realign/04_realign_runs.sh) realigned the 29 runs listed by [`03_list_runs.sh`](06_realign/03_list_runs.sh), and the 6 more with cut-off STAR junction files (see [Cut-off STAR junction files](#cut-off-star-junction-files)). SRR6237211 (SRP095033) is a reference-compressed `.sra` file: `fastq-dump` needs the 22 GRCm38 reference sequences it uses, downloaded from NCBI by [`07_get_refseq.sh`](06_realign/07_get_refseq.sh). [`05_check_realigned.sh`](06_realign/05_check_realigned.sh) compares each realigned run with its 2020 files, line by line regardless of order (`processed-data/mouse/06_realign/05_check_realigned/check.tsv`). Every line of every 2020 file is in the realigned file, except 70 malformed lines where the 2020 file has a gap: the 2020 per-run files of these runs are not only truncated, they also miss blocks of lines in the middle, with the lines on each side of a gap glued together (for example `chrchr13`). So the realigned files are the 2020 files without the damage.

[`06_reunify.sh`](06_realign/06_reunify.sh) then ran `01_unify.sh` (with `REALIGNED=1`), `01_sync_to_recount3.R` and the junction steps again for the 21 projects of the 29 runs. The unifier keeps one attempt folder per run by its name without trailing digits (`find_done.sh`), so the realigned runs are linked as `realigned_<run>_att0` to keep runs of the same project apart. All 29 samples were added back to the gene, exon and junction files, and the published samples of these projects kept the same junction counts.

## Are the published counts inflated or scrambled?

If the published counts of the affected genes were uniformly inflated, log fold changes would be the same as with the correct counts. Or are they scrambled? [`code/mouse/04_explore/01_published_vs_new.R`](04_explore/01_published_vs_new.R) compares the published and new gene counts of SRP170963 for its 368 published samples. They are scrambled:

* 31,857 of the 55,421 genes have different counts in at least one sample, all of them on chr16 to chr19, chr2 to chr9, chrM, chrX and chrY.
* For these genes, the Spearman correlation between the published and new counts across samples has a median of -0.032 to -0.003 depending on the chromosome, instead of 1, and the standard deviation of log2(published / new) across samples has a median of 0.6 (chrY) to 5.4 (chrM), instead of 0 (`per_chromosome.tsv`). So the ratio between the published and the correct counts is not the same across samples.
* In a limma-voom analysis of TREM2 knockout versus wild type (328 samples that passed the authors' quality checks, adjusting for the sorting gate, 7,674 expressed genes), the log fold changes of the 4,920 genes with different published counts have a correlation of 0.12 with those from the new counts. The new counts find 111 of these genes differentially expressed (FDR < 5%), and the published counts find none of them (`de_summary.tsv`).
* The 2,754 genes with correct published counts have log fold changes with a correlation of 0.98, but only 22 genes are differentially expressed with both sets of counts (60 with the new counts, 43 with the published ones), since the wrong counts also change the library sizes and the normalization factors.

The tables are in `processed-data/mouse/04_explore/01_published_vs_new` and the plots in `plots/mouse/04_explore/01_published_vs_new/published_vs_new.pdf`. We ran it on macOS (log in `code/mouse/04_explore/logs`) with a copy of the new SRP170963 gene sums file from JHPCE; [`01_published_vs_new.sh`](04_explore/01_published_vs_new.sh) runs it at JHPCE.

## Full run

All 1,843 affected projects and the 2 pilot controls were unified and synced on 2026-12-15 and 16 (logs in `code/mouse/02_unify/logs/full*` and `code/mouse/03_sync/logs/full*`). SRP150473 took 8 hours to unify and 11 to sync. [`03_final_check.sh`](03_sync/03_final_check.sh) (`processed-data/mouse/03_sync/03_final_check/final_check.txt`) checks that:

* Every project has its comparisons, with all 6 gene and exon files, synced after its last unify, and every file has every sample of the recount3 metadata (`all_metadata_samples_present`), so `recount3::create_rse()` can load all of them.
* The M023 gene and exon counts changed in all 1,843 affected projects (102,776 samples changed). The 2 controls have the same counts as the published files. The ERCC and SIRV files are only written for the 28 projects where samples were added (38 samples: the 29 realigned runs and 9 runs rebuilt from their BigWig files); their counts are the same for the published samples.
* 33 projects get new junction files: 28 with samples added (the 38 samples) and 6 with a replaced sample (SRP126833 has both).
* The unify of every project with a realigned run used it.
* [`02_release_manifest.sh`](03_sync/02_release_manifest.sh): 3,897 files to upload (58.8 GB) in `release/`, and 11,169 files (58.9 GB) in `complete/`, with all md5 sums matching.

## Open questions

* Runs without BigWig files cannot be rebuilt. For example, the backup folder of SRR8249377 (SRP170963) has no `all.bw` file; its `exon_bw_count` files are complete, so it does not need a rebuild. Such runs would be left out and listed in `excluded_runs.tsv`; in the full run, every run left out was realigned.
* How the 2020 unifier grouped projects, to confirm why projects without truncated files of their own have wrong counts (see [Pilot results](#pilot-results)).

## Errors at the end of chrY in 354 other projects

[`code/chr_sums`](../chr_sums) compared the sums by chromosome of the published gene and exon files of 10,093 mouse projects with those of the per-run files (2026-12-23, 416,803 samples; the other 402 published samples have no per-run files at JHPCE). The other 23 mouse projects, added to recount3 from 2021 to 2025, have no BigWig or per-run files at JHPCE and were not read:

* The new files of the 1,843 projects are right in every chromosome (104,256 samples), and the published files of all 1,843 have errors.
* **354 other projects have errors too, only at the end of chrY**: 9,468 of their samples, in both the gene and exon sums. They are all in tranche 8 (projects ending in 8). In 947 of these samples, the errors are in the exons from chrY:90,422,417 to the end (67 of the 73 exons; the other 6 have no reads), and all the exons before are right. The genes there are `Gm20837`, `Gm29503`, `Gm28300`, `Gm28301`, `Gm21860`, `Mid1-ps1`, `Gm47283`, `Gm21748` and `Gm21742`. The list is in `processed-data/chr_sums/07_mouse_chrY/projects.tsv`.
  They were made again from the per-run files on 2026-12-23 (`code/chr_sums/11_remake.sh`). Only chrY changed, in the 9,468 samples, and all the sums by chromosome are now right. The 708 new files are in `processed-data/chr_sums/11_remake/release/mouse` (not in git), and have to be released with those of the 1,843 projects.
* The published values of SRR6329241 (SRP120006) are right: this run was processed twice, and they are those of its other copy, in tranche 6.
* The other 7891 projects are right, and 5 could not be compared, because none of their samples have per-run files at JHPCE.

## SRR6040024 (SRP117703)

The scan of the STAR junction files of all the projects, on 2026-12-28 (`code/final_checks`), found one more that was cut off, in a project that issue 62 does not affect: SRR6040024 ends in chr11, and lacks 62,354 reads with junctions in later chromosomes. It was aligned again: its 72,468 published junctions have the same counts, and it has 43,705 more (116,173). The other 31 samples of the project do not change. The new junction and `recount_qc` files are in the release.

## Damaged BigWig files and QC values

The total coverage of every BigWig file was compared with `recount_qc` on 2026-12-23 (see "Check of every BigWig file" in [`gencode_latest_counts_plan.md`](../../gencode_latest_counts_plan.md)):

* 14 mouse runs of 7 projects have a damaged `all.bw` file, realigned in `code/gencode_latest/26_realign.sh`. The public files are the damaged ones, and have to be replaced. Their published gene and exon sums are right.
* SRR7334195 (SRP150473) has 0 in the `bc_auc` columns of its published `recount_qc`, because its `bamcount_auc.tsv` is empty. [`01_fix_auc.sh`](07_fix_auc/01_fix_auc.sh) computes them from its BigWig and exon files, and writes the new `recount_qc` file, to be released with the other fixes.
* The `recount_qc` files of 10,088 of the 10,116 mouse projects have a typo in a column name, `Iintron_sum_%` instead of `intron_sum_%`. [`02_fix_intron_name.sh`](07_fix_auc/02_fix_intron_name.sh) writes them with the right name, and checks that nothing else changes. Its SRP150473 file also has the new values of SRR7334195, so release that one and not the one by `01_fix_auc.sh`.
* The 38 samples that were missing from the published gene, exon and junction files also have 0 in `intron_sum` and the junction columns of their published `recount_qc`, and 19 of them in the `bc_auc` columns too, so `transform_counts()` cannot scale their counts. [`03_fix_added_qc.sh`](07_fix_auc/03_fix_added_qc.sh) fills them in from the QC tables that recount-unify made with our runs, and from the new junction files. It also updates the junction columns of the 6 samples that had a cut-off STAR junction file (for example, the `junction_coverage` of SRR6378535 goes from 133,412,467 to 4,578,286, because of the bogus count of 133,294,088).
  * Check: computed in the same way, the values of the other 37,634 samples of these 33 projects are the published ones, other than those of SRR7334195, whose `bamcount_auc.tsv` is empty (it keeps the values by `01_fix_auc.sh`).
  * No other human or mouse sample with more than 10,000 uniquely mapped reads has 0 in all these columns.
  * Its 33 files have all the fixes of `02_fix_intron_name.sh` and `01_fix_auc.sh`, so release them instead of the ones of those scripts.
