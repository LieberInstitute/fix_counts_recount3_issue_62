# New files for recount3 (December 2026)

All the files to add or replace in the recount3 mirrors: the fixes for [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), the other errors that we found while checking everything, and gene and exon counts for 3 new annotations. **73,483 files, 966.6 GB**, in the layout of `recount3/release`. Status: ready, not uploaded yet (2026-12-28).

At JHPCE: `/dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62/release`

## What documents the changes

| File | Contents |
|---|---|
| `README.md` | This summary |
| [`manifest.tsv.gz`](manifest.tsv.gz) | One row per file: path, whether it is added or replaces a public file (`action`), why (`change`), organism, source, project, size and md5 sum, and the size, ETag and date of the public file on S3 |
| [`changed_samples.tsv.gz`](changed_samples.tsv.gz) | One row for each of the 136,839 samples with changes in the files that recount3 already had, and which of its genes, exons, junctions, `recount_qc` and BigWig files were `corrected` or `added` |
| [`samples_without_new_counts.tsv.gz`](samples_without_new_counts.tsv.gz) | The 12,145 samples that are not in the files of the new annotations |
| [`summary.tsv`](summary.tsv) | Files, projects and size of each change |
| `md5sums.txt.gz` | The md5 sums of the manifest, for `md5sum -c` (only at JHPCE) |
| `files/` | The files to upload (only at JHPCE) |

## Files that replace public ones

| `change` | Files | Projects | What was wrong |
|---|---|---|---|
| `mouse_issue62_counts` | 3,798 | 1,843 mouse | Gene and exon counts of other samples, from some point of the chromosomes on (issue 62). Corrects 102,776 samples, and adds 38 samples of 28 projects that were missing, which made `create_rse()` fail |
| `mouse_issue62_junctions` | 99 | 33 mouse | Exon-exon junctions of the 38 missing samples, and of 6 samples with incomplete junctions |
| `mouse_tranche8_counts` | 708 | 354 mouse | Gene and exon counts at the end of chrY, in 9,468 samples |
| `human_tranche4_exons` | 1,868 | 467 human | Exon counts of another sample from chr5:34,890,160 to the end of chr5, and in chr6 to chr9, chrX, chrY and chrM, in 15,472 samples. The gene counts are right |
| `human_tranche9_exons` | 1,346 | 338 human | Exon counts at the end of chrY (from 25,455,294), in 7,751 samples. The gene counts are right |
| `human_SRP076277_genes` | 4 | SRP076277 | Gene counts of SRR3647494 that were too small in chr21, chr22 and chrX |
| `human_LIBD_junctions` | 6 | BSP1_DLPFC, BSP2_DLPFC, BSP2_HIPPO | Empty columns in the `MM` files, which gave most samples the junctions of another sample |
| `human_SRP133209_junctions` | 3 | SRP133209 | SRR6757165 had only 50,147 of its 123,612 junctions |
| `mouse_qc` | 10,088 | 10,088 mouse | A typo in a column name of `recount_qc`, `Iintron_sum_%` instead of `intron_sum_%`. 45 samples also have new values: the 38 that were missing, the 6 with new junctions, and SRR7334195, whose total coverages were 0 |
| `human_qc` | 2 | SRP131037, SRP133209 | `recount_qc`: total coverages of 0 for SRR6496905, and the junction totals of SRR6757165 |
| `bigwigs` | 264 | 27 mouse, 2 human | BigWig files that were empty (all zeros), cut off or damaged: 262 mouse samples, SRR3647494 and ERR2136250 |
| `mouse_project_list` | 1 | | The list of all the mouse samples: adds the 38 samples that were missing, and drops 56 runs of SRP150473 that are not in its metadata or count files |

Files are only included for the annotations whose counts change. The `ERCC` and `SIRV` counts were right in every project, so they are only replaced in the 28 mouse projects with samples added.

## New files

| `change` | Files | Contents |
|---|---|---|
| `new_annotations` | 6 | Gene and exon GTF files of the 3 annotations |
| `new_counts` | 55,290 | Gene and exon counts of 778,553 samples: 8,776 human and 10,093 mouse projects |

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

| To use | Version |
|---|---|
| Corrected gene and exon counts, `recount_qc` and BigWig files | Any. **But recount3 does not check if the files in its cache have changed**: users who downloaded a file before need to remove it, for example with `recount3_cache_rm()`, which removes all of them |
| Junctions of projects where some samples have no junctions | 1.24.9 (Bioconductor 3.24) or 1.25.12 (devel). Older versions stop with an error |
| The name `intron_sum_%` with older copies of the mouse `recount_qc` files | 1.24.22 or 1.25.25 |
| GENCODE v50, RefSeq R202611 and GENCODE M25 | None yet: it needs an update |

The update of recount3 (devel and `RELEASE_3_24`), once the files are public:

* Add the 3 annotations.
* Remove or change the warning of `create_rse()` about the 1,843 mouse projects (since 1.24.13 and 1.25.16), as their files will be right. The documentation also says that no human projects were affected, which is not true for the exons.
* Replace the old copies of the corrected files in the cache of the user, or explain how to.
* ANSWER_ALS_V5 with the new annotations: `create_rse()` would stop, because 665 samples of its metadata are not in the count files. `create_rse_manual()` has a `samples` argument (since 1.24.16) to choose the others.
* Not about these files: recount3 only keeps the samples that are in all the metadata files of a project. 13,137 human samples of 423 projects are not in the public `recount_pred` files, so `create_rse()` leaves them out without a message, for any annotation ([`08_metadata_rows.sh`](../code/release/08_metadata_rows.sh), and the list in `processed-data/release/08_metadata_rows/missing.tsv`). Their counts are in the count files.

## Uploading

Only `files/` has to be uploaded. To see what would be copied to S3, without copying anything:

```bash
aws s3 sync --dryrun /dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62/release/files s3://recount-opendata/recount3/release
```

* Never use `--delete`: it would remove all the public files that are not in this folder.
* Do not use `--size-only`: a corrected file can have the same size as the public one. Without it, `sync` uploads the files with another size, or newer than the public ones.
* Upload the corrected counts, junctions, `recount_qc` files and list of samples together, since they go together. The new annotations do not depend on them.
* For IDIES, use the same paths. IDIES has fewer projects than S3.
* To check the upload, the manifest has the size and md5 sum of each file. S3's ETag is only the md5 sum of the files that were not uploaded in parts.

The files are hard links to the outputs of the scripts of this repository, so they do not use more space, but editing a file here changes the original.

## Checks

* Every file was read completely for its md5 sum, and all the gzip files decompress without errors ([`04_md5.py`](../code/release/04_md5.py)).
* Compared with the list of the public files ([`06_manifest.py`](../code/release/06_manifest.py)): the 55,296 files of the new annotations are not public yet, and the other 18,187 replace public files that are different.
* The 1,618 files that were made again without changes (1,612 of them `ERCC` and `SIRV`) have the same counts as the public ones, and are not included ([`03_build.py`](../code/release/03_build.py)).
* recount3 1.24.22 loads 8 projects from this folder, at least one for each type of change in the counts and junctions ([`07_test_release.R`](../code/release/07_test_release.R)). The exons that are in both the corrected and the new annotations have the same counts in both, and so do the genes with the same exons. The junction totals of every sample are those of its `recount_qc`.

How each file was made and checked: [`code/mouse/README.md`](../code/mouse/README.md), [`human_plan.md`](../human_plan.md), [`code/chr_sums/README.md`](../code/chr_sums/README.md) and [`gencode_latest_counts_plan.md`](../gencode_latest_counts_plan.md).
