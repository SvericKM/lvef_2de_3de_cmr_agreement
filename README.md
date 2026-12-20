# Analysis code: AI-derived versus clinician-reported LVEF

R code of the statistical analysis and Python code of the EchoNet-Dynamic preprocessing for the
manuscript on AI-derived left ventricular ejection fraction from routine 2D echocardiograms against
3D echocardiography and serial CMR.

The patient data cannot be shared, and no data are included. Variable names are generic.

## Files

```
R/lvef_analysis.R   all functions of the statistical analysis; packages in the library() lines at the top
python/             echonet_pipeline.py: preprocessing of DICOM loops and EchoNet-Dynamic inference
```

The analysis was run in R 4.0.3. Bootstrap confidence intervals use 10,000 resamples (percentile method).

## EchoNet-Dynamic (python/echonet_pipeline.py)

The script converts apical four-chamber DICOM loops to 112 x 112 videos (square crop, sector mask,
lossless FFV1), normalises them, detects the cardiac cycles with the EchoNet-Dynamic segmentation
model and estimates the EF per beat with the R(2+1)D model; the per-beat estimates are averaged per
recording. The pretrained checkpoints from https://github.com/echonet/dynamic are used unchanged.

```
python echonet_pipeline.py --input-dir DICOM_FOLDER --output-dir OUT_FOLDER \
    --weights deeplabv3_resnet50_random.pt --ef-weights r2plus1d_18_32_2_pretrained.pt
```

The software versions are printed at the start of each run.

## Data frames and variables

- `df`: one row per examination (main 2DE cohort, or 3DE cohort), with `lvef_clin`, `lvef_ai`,
  `lvef_3d`, `edv_*`, `esv_*`, `reduced_3d`, `age`, `bmi`, `sex_male`, `rhythm`, `window`, `lvh`,
  `dilation`, `lvedd`, `reader`
- `df_serial`: surveillance cohort, one row per patient, `base_*` and `fu_*` for `clin`, `ai` and `cmr`
  (e.g. `base_clin_ef`, `fu_cmr_ef`, `base_cmr_edv`)
- `df_main`, `df_excluded`: examinations with and without an AI-derived LVEF

Differences are clinician minus AI, and echocardiography minus reference (3DE or CMR).

## Where each result comes from

| Result | Function |
|---|---|
| Sample size | `icc_sam_calc` |
| Table 1, cohort comparisons | `compare_cont`, `compare_cat` |
| Fig. 2a-b, Table 2: bias and limits of agreement, ICC, MAE | `ba_stats`, `icc_agree`, `mae_boot` |
| Proportional bias: LVEF (Pearson R), volumes (regression, also log) | `pb_ef`, `pb` |
| Fig. 2c and the supplementary subgroup tables (volumes, each method against 3DE) | `subgroups` |
| Multivariable model of the clinician-AI difference | `model_diff` |
| Right ventricular pacing, regression and matching | `pace_vs_sinus` |
| Fig. 3c, ROC analysis and DeLong test | `auc_fun` |
| Fig. 3d, MAE ratio overall and by subgroup | `mae_ratio`, `subgroups_3d` |
| Deming regression against 3DE, slope difference | `deming`, `deming_3d` |
| Beat-to-beat coefficient of variation (frame timing) | `compute_cv`, `bootstrap_ci` |
| Fig. 4, Table 3: repeatability coefficient, within-subject CoV, change | `rc_cov_boot` (uses `calc_rc`, `calc_cv`), `rc_cov_diff` |
| Declines of more than 10 EF units | `decline_10` |
| Table 3, agreement with same-day CMR | `agreement_vs_cmr` |
| Examinations with and without an AI-derived LVEF | `excluded_vs_final` |
| Change in LVEF against change by CMR | `change_vs_cmr` |
| Repeatability coefficient by end-diastolic volume | `rc_by_edv` |
| Agreement with 3DE by tertile of end-diastolic volume | `by_edv_3d` |
| Between- and within-patient variance | `var_split` |
| Disagreement at 10 EF units and at 40% and 50% | `disagreement` |
| 2DE cutoffs and guideline thresholds against 3DE | `cutoffs_3d` |
| Agreement by reporting cardiologist | `by_cardiologist` |

Fig. 1 (study design) is a schematic and was not produced with code.
