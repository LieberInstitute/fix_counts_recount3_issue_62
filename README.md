# fix_counts_recount3_issue_62

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25820933.svg)](https://doi.org/10.5281/zenodo.25820933)

Fix the recount3 files affected by [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), where the published counts of some samples belong to other samples, and all the other errors that we found when checking every human and mouse project. The recount3 documentation explains the issue at <https://rna.recount.bio/docs/raw-files.html#wrong-counts>. While fixing it, we also found samples missing from the published files and exon-exon junction counts made from incomplete per-run files.

## Release

All the new files have been on S3 since 2026-12-29, and are identical to ours ([check 11](CHECKS.md#11-the-public-files-after-the-upload)). The copy at IDIES was updated on 2026-12-30 for the projects that it has ([check 12](CHECKS.md#12-the-copy-at-idies)). [`release/README.md`](release/README.md) explains everything that is new, with a list of the files and of the samples that change, and the versions of the recount3 R package they need. The scripts are in [`code/release`](code/release).

## Are the files right now?

Yes, on S3 and as far as we can tell: [`CHECKS.md`](CHECKS.md) has all the checks, what they found, how sure we are about each type of file, and what we could not check.

## Organisms

* Mouse: done. The gene, exon and junction files of the 1,843 affected projects were remade on 2026-12-15 and 16, and are part of the release. See [`code/mouse/README.md`](code/mouse/README.md).
* Human: done. The checks, what they found and the fixes, step by step, are in [`human_plan.md`](human_plan.md).

Counts for GENCODE v50, RefSeq R202611 (human) and GENCODE M25 (mouse), from the BigWig files of every sample: done, see [`gencode_latest_counts_plan.md`](gencode_latest_counts_plan.md).

## Layout

Each organism has its own folders, with numbered steps:

* `code/<organism>/<step>`: the scripts, with their SLURM logs in `logs/`.
* `processed-data/<organism>/<step>/<script>`: their outputs.
* `plots/<organism>/<step>/<script>`: their plots.
* [`raw-data`](raw-data): a link to the recount3 files at JHPCE, used by both organisms.
* [`code/reproduce_SRP170963.R`](code/reproduce_SRP170963.R): repeats the checks of issue 62 for SRP170963 with the corrected public files, using only `recount3` and ENA.
* [`code/update_style.R`](code/update_style.R): styles all the R code.

## JHPCE location

`/dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62`

## License

[MIT](LICENSE). `run_recount_unify.sh` and `get_unify_refs.sh`, in [`processed-data/mouse/01_setup`](processed-data/mouse/01_setup), are unchanged copies from [langmead-lab/monorail-external](https://github.com/langmead-lab/monorail-external), which also has an [MIT license](processed-data/mouse/01_setup/LICENSE.monorail-external).

## Internal

* JHPCE permissions: `lieber_lcolladotor` and `recount3` have read, write and execute access (with inherited NFSv4 ACLs) to `/dcs07/lieber/lcolladotor/recount3_LIBD001`. After copying files in with `rsync -a`, `cp -p` or Cyberduck, re-run `bash /dcs07/lieber/lcolladotor/recount3_LIBD001/update_permissions.sh /dcs07/lieber/lcolladotor/recount3_LIBD001` from a compute node.
* This repository follows the structure of [LieberInstitute/template_project](https://github.com/LieberInstitute/template_project).
