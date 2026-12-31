# New files for recount3 (December 2026)

All the files to add or replace in the recount3 mirrors: the fixes for [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), the other errors that we found while checking everything, and gene and exon counts for 3 new annotations. **73,498 files, 968.1 GB**, in the layout of `recount3/release`. Status: on S3 since 2026-12-29, and at IDIES since 2026-12-30 for the projects that it has.

How we checked that these files, and all the others of recount3, are right: [`CHECKS.md`](../CHECKS.md).

At JHPCE: `/dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62/release`

## What documents the changes

| File | Contents |
|---|---|
| `README.md` | This summary |
| [`manifest.tsv.gz`](manifest.tsv.gz) | One row per file: path, whether it is added or replaces a public file (`action`), why (`change`), organism, source, project, size and md5 sum, and the size, ETag and date of the public file on S3 |
| [`changed_samples.tsv.gz`](changed_samples.tsv.gz) | One row for each of the 136,847 samples with changes in the files that recount3 already had, and which of its genes, exons, junctions, `recount_qc` and BigWig files were `corrected` or `added` |
| [`samples_without_new_counts.tsv.gz`](samples_without_new_counts.tsv.gz) | The 12,145 samples that are not in the files of the new annotations |
| [`summary.tsv`](summary.tsv) | Files, projects and size of each change |
| `md5sums.txt.gz` | The md5 sums of the manifest, for `md5sum -c` (only at JHPCE) |
| [`upload_to_s3.sh`](upload_to_s3.sh), [`s3_to_idies.sh`](s3_to_idies.sh), [`verify_upload.py`](verify_upload.py) | Scripts to upload the files and check them, see [Uploading](#uploading) |
| [`s3_only_to_idies.py`](s3_only_to_idies.py) | Copies to IDIES the projects that are only on S3, see [Projects that are only on S3](#projects-that-are-only-on-s3) |
| [`idies_mouse_list/`](idies_mouse_list) | The list of mouse samples for IDIES only, see [Uploading](#uploading) |
| `files/` | The files to upload (only at JHPCE) |

## Files that replace public ones

| `change` | Files | Projects | What was wrong |
|---|---|---|---|
| `mouse_issue62_counts` | 3,798 | 1,843 mouse | Gene and exon counts of other samples, from some point of the chromosomes on (issue 62). Corrects 102,776 samples, and adds 38 samples of 28 projects that were missing, which made `create_rse()` fail |
| `mouse_issue62_junctions` | 99 | 33 mouse | Exon-exon junctions of the 38 missing samples, and of 6 samples with incomplete junctions |
| `mouse_SRP117703_junctions` | 3 | SRP117703 | SRR6040024 had only 72,468 of its 116,173 junctions, as its STAR file was cut off in chr11 |
| `mouse_tranche8_counts` | 708 | 354 mouse | Gene and exon counts at the end of chrY, in 9,468 samples |
| `human_tranche4_exons` | 1,868 | 467 human | Exon counts of another sample from chr5:34,890,160 to the end of chr5, and in chr6 to chr9, chrX, chrY and chrM, in 15,472 samples. The gene counts are right |
| `human_tranche9_exons` | 1,346 | 338 human | Exon counts at the end of chrY (from 25,455,294), in 7,751 samples. The gene counts are right |
| `human_SRP076277_genes` | 4 | SRP076277 | Gene counts of SRR3647494 that were too small in chr21, chr22 and chrX |
| `human_LIBD_junctions` | 6 | BSP1_DLPFC, BSP2_DLPFC, BSP2_HIPPO | Empty columns in the `MM` files, which gave most samples the junctions of another sample |
| `human_SRP133209_junctions` | 3 | SRP133209 | SRR6757165 had only 50,147 of its 123,612 junctions |
| `mouse_qc` | 10,088 | 10,088 mouse | A typo in a column name of `recount_qc`, `Iintron_sum_%` instead of `intron_sum_%`. 46 samples also have new values: the 38 that were missing, the 7 with new junctions, and SRR7334195, whose total coverages were 0 |
| `human_qc` | 2 | SRP131037, SRP133209 | `recount_qc`: total coverages of 0 for SRR6496905, and the junction totals of SRR6757165 |
| `bigwigs` | 271 | 29 mouse, 4 human | 264 BigWig files that were empty (all zeros), cut off or damaged: 262 mouse samples, SRR3647494 and ERR2136250. The other 7 were of another alignment of the same sample than its counts, with a total coverage less than 0.0005% different: 5 of ERP006000 and SRP237268 (mouse), SRR2094321 and SRR7345989 |
| `human_project_list` | 1 | | The list of all the LIBD samples: adds the 263 of the project DGGCL, which had files but was not in the list, so `available_projects()` did not show it |
| `mouse_project_list` | 1 | | The list of all the mouse samples: adds the 38 samples that were missing, and drops 56 runs of SRP150473 that are not in its metadata or count files |

Files are only included for the annotations whose counts change. The `ERCC` and `SIRV` counts were right in every project, so they are only replaced in the 28 mouse projects with samples added.

## New files

| `change` | Files | Contents |
|---|---|---|
| `new_annotations` | 6 | Gene and exon GTF files of the 3 annotations |
| `new_counts` | 55,294 | Gene and exon counts of 778,816 samples: 8,777 human and 10,093 mouse projects |

| Name in the files | Annotation | Genome |
|---|---|---|
| `G050` | GENCODE v50, human | GRCh38 |
| `R202611` | RefSeq `RS_2026_11`, human | GRCh38 |
| `M025` | GENCODE M25, mouse, the last release for GRCm38 | GRCm38 |

They were counted from the BigWig files of each sample. Differences with the older annotations:

* The exon files have one row for each unique exon. An exon in 2 or more genes has all their ids in `gene_id`.
* They do not have the `ERCC` and `SIRV` spike-ins, which stay in their own files.
* **12,145 samples are not in them**, as they have no BigWig files: all the samples of 105 human and 23 mouse SRA projects added to recount3 after 2020, and 831 samples of 2 `ANSWER_ALS` projects (665 of the 1,117 of ANSWER_ALS_V5, and all the 166 of ANSWER_ALS). Their counts for the older annotations do not change.
* The library sizes of a sample can differ between annotations, as each one has different ribosomal and other abundant RNAs.

## recount3 R package versions

| To use | Bioconductor 3.24 | Bioconductor devel |
|---|---|---|
| GENCODE v50, RefSeq R202611 and GENCODE M25 | 1.24.23 | 1.25.26 |
| Corrected files, when there are old copies in the user's cache: they are downloaded again | 1.24.23 | 1.25.26 |
| 1,754 samples of 59 human projects that are not in the `recount_pred` file of their project ([`08_metadata_rows.sh`](../code/release/08_metadata_rows.sh)), which older versions drop without a message | 1.24.23 | 1.25.26 |
| Corrected files, without old copies in the cache | Any | Any |
| Junctions of projects where some samples have no junctions. Older versions stop with an error | 1.24.9 | 1.25.12 |

1.24.23 and 1.25.26 need the files on S3, as they offer the new annotations. Both passed `R CMD check` with the public files on 2026-12-30, before the copy at IDIES changed. 1.24.24 and 1.25.27 only update a test, which expected the old number of mouse projects at IDIES. Users with older versions can remove the old copies with `recount3_cache_rm()`, which removes all the files of recount3.

## Uploading

The files go first from JHPCE to S3, and then from S3 to IDIES. `http://duffel.rail.bio/recount3`, the default address of the R package, sends users to S3, so they get the new files as soon as they are there.

**To S3**, in this folder at JHPCE, with AWS credentials that can write to `s3://recount-opendata`. Each step is a SLURM job in the `transfer` partition, and has to finish before the next one:

```bash
sbatch -J check     upload_to_s3.sh check      # the files are those of the manifest
sbatch -J dryrun    upload_to_s3.sh dryrun     # what would be uploaded, without uploading it
sbatch -J corrected upload_to_s3.sh corrected  # replaces the files with errors
sbatch -J new       upload_to_s3.sh new        # adds the new annotations
sbatch -J verify    upload_to_s3.sh verify     # compares S3 with the manifest
```

* `dryrun` has to give 18,198 corrected and 55,300 new files. It takes about 30 minutes.
* The script never deletes files from S3. It does not use `--size-only`, as a corrected file can have the same size as the public one.
* If a step stops, submit it again: it only uploads what is missing.
* `corrected` (178.3 GB) goes first because its counts, junctions, `recount_qc` files and lists of samples go together. `new` (789.8 GB) does not depend on them.

**To IDIES**, with [`s3_to_idies.sh`](s3_to_idies.sh), on a computer that can write to its folder. It is a draft: `DEST` has to be edited. IDIES has fewer projects than S3, so it only copies the files of the projects that it has, unless `ALL=1`. It compares each file with its md5 sum before replacing the old one.

```bash
bash s3_to_idies.sh list
bash s3_to_idies.sh copy
python3 verify_upload.py <the folder of IDIES>
```

Chris Wilks ran the steps for S3 on 2026-12-29 ([logs](../code/release/logs), `upload_to_s3.*.txt`) and those for IDIES on 2026-12-30 ([result of `verify_upload.py`](../code/release/logs/s3_to_idies.verify.tsv)).

**IDIES has its own list of mouse samples**, [`idies_mouse_list/sra.recount_project.MD.gz`](idies_mouse_list), in `mouse/data_sources/sra/metadata/`. `s3_to_idies.sh` first copied the one of S3, which has 28 projects that IDIES does not have, so recount3 listed them there but could not load them. Chris Wilks replaced it on 2026-12-31. The list for IDIES is the same without them ([`14_idies_mouse_list.py`](../code/release/14_idies_mouse_list.py)). The script now skips this file. `verify_upload.py` now says that this file has another size, which is expected.

### Projects that are only on S3

IDIES has the projects of the original recount3 release. S3 also has 169 human and mouse projects added later (`LIBD`, `ANSWER_ALS`, `TARGET_ALS`, `ega` and more from SRA), and all the rat, pig and rabbit data: 20,451 files, 1.9 TB on 2026-12-31. [`s3_only_to_idies.py`](s3_only_to_idies.py) copies them to IDIES, so it has everything that S3 has. It is a single file that only needs `python3` (3.6 or newer) and `curl`, on a computer that can write to the folder of IDIES:

```bash
python3 s3_only_to_idies.py list <the folder of IDIES>    # what is missing: changes nothing
python3 s3_only_to_idies.py copy <the folder of IDIES>    # copies it, 8 files at the same time
python3 s3_only_to_idies.py lists <the folder of IDIES>   # makes the new projects visible
python3 verify_upload.py <the folder of IDIES>
```

* `list` compares all the files on S3 with the folder, so it does not depend on our list. We expect 20,441 files to copy (1,896 GB), and 13 lists of projects: 10 new ones, and those of human (`homes_index` and `sra`) and mouse (`sra`), which IDIES has without the new projects. It also reports, without changing them, the files with another size at IDIES.
* `copy` compares each file with the checksum of S3 before giving it its name. If it stops, run it again.
* `lists` goes last, and only works if no file is missing, so recount3 never lists a project at IDIES that it can't load. It saves the old lists in `s3_only.old_lists/`.
* The mouse list of [`idies_mouse_list/`](idies_mouse_list) is no longer needed after this, and `verify_upload.py` will find the 73,498 files of the release.
* To try it first with something small, such as rat (52 GB): `ONLY=rat/ python3 s3_only_to_idies.py list <the folder of IDIES>`, and the same for the other steps.

Before IDIES has the new lists, recount3 needs version 1.24.27 (Bioconductor 3.24) or 1.25.30 (devel), because a test of the previous ones expects IDIES to only have the original human data sources. The functions of the package are not affected.

The files in `files/` are hard links to the outputs of the scripts of this repository, so they do not use more space, but editing a file here changes the original.

## Checks

* Every file was read completely for its md5 sum, and all the gzip files decompress without errors ([`04_md5.py`](../code/release/04_md5.py)).
* Compared with the list of the public files ([`06_manifest.py`](../code/release/06_manifest.py)): before the upload, the 55,300 files of the new annotations were not public, and the other 18,198 replaced public files that were different.
* The 1,618 files that were made again without changes (1,612 of them `ERCC` and `SIRV`) have the same counts as the public ones, and are not included ([`03_build.py`](../code/release/03_build.py)).
* recount3 1.24.22 loads 10 projects from this folder, at least one for each type of change in the counts and junctions ([`07_test_release.R`](../code/release/07_test_release.R)). The exons that are in both the corrected and the new annotations have the same counts in both, and so do the genes with the same exons. The junction totals of every sample are those of its `recount_qc`.
* recount3 1.25.26 loads the genes and exons of the new annotations in 8 projects, also when some samples do not have them, or are not in `recount_pred`, and stops with a clear error for ANSWER_ALS, where no sample has them ([`11_test_package.R`](../code/release/11_test_package.R)).
* `s3_only_to_idies.py` was tested with the list of all the files on S3 (1,156,453) and a simulated copy of IDIES, where it found the 20,451 files; with a real copy of the rat annotations; and with wrong checksums, a file that does not exist, and an interrupted copy. The folders missing at its public website are the same 20,451 files, and 2,500 random folders of the projects that IDIES has were complete.
* The upload scripts were tested without uploading anything: `upload_to_s3.sh dryrun` would upload the 18,198 corrected and 55,300 new files, and `s3_to_idies.sh` was used with a small folder.
* After the upload to S3, the 73,498 public files are identical to these ([`12_verify_s3.sh`](../code/release/12_verify_s3.sh)), and recount3 1.24.23 replaces the old files of a user's cache with them ([`13_test_old_cache.R`](../code/release/13_test_old_cache.R)).

All the checks, also those of the files that did not change: [`CHECKS.md`](../CHECKS.md). How each file was made: [`code/mouse/README.md`](../code/mouse/README.md), [`human_plan.md`](../human_plan.md), [`code/chr_sums/README.md`](../code/chr_sums/README.md) and [`gencode_latest_counts_plan.md`](../gencode_latest_counts_plan.md).
