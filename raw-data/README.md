# raw-data

* `recount3`: soft link to the recount3 files at `/dcs04/hansen/data/recount3` from the Hansen lab. We use the per-run recount-pump outputs for mouse at `recount3/mouse_tranche_backups/sra_mouse_v1_*`, organized as `study_loworder/study/run_loworder/run/<attempt directory>`. Note that `/dcs04/hansen` is nearly full, so we write all outputs to `/dcs07/lieber`.

We created the soft link with:

```bash
cd /dcs07/lieber/lcolladotor/recount3_LIBD001/fix_counts_recount3_issue_62/raw-data
ln -s /dcs04/hansen/data/recount3 recount3
```
