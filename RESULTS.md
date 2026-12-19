# insitro benchmark: predicting Phase II -> III clinical trial success

## Data

- Cohort: **918 target-indication (T-I) pairs**, 443 successes (prevalence 0.483), 402 targets, 137 indications. Metabolic: 359 pairs (170 successes); cardiovascular: 561 pairs (275 successes); 2 pairs are in both areas.
- Source: Minikel et al. 2024 (Nature) public Pharmaprojects-derived target-indication table; succ_2_3 (Phase II->III) non-missing; indication area metabolic or cardiovascular.
- **Caveat:** insitro's post reports metabolic n=301 (131 successes) and cardiac n=339 (146 successes). That filtered subset is unpublished and cannot be reconstructed exactly, so this benchmark uses the full public Minikel et al. 2024 metabolic/cardiovascular Phase II->III cohort.

## Protocol

- Primary evaluation: **strict target-grouped (gene) 5-fold CV**, repeated with 5 seeds (0-4); out-of-fold (OOF) predictions averaged over repeats. A target never appears in both train and test.
- Leakage diagnostics: naive random stratified 5-fold CV, and indication-grouped 5-fold CV (holds out indications but lets the same target appear in train and test).
- 5-fold CV with the same grouping inside each outer training fold: inner-OOF indication target encoding for training rows, and inner-OOF predictions for Platt/isotonic calibrators. target encoding, median imputation, model and calibrators fitted on outer-training folds only.
- Significance: paired DeLong test on OOF scores (AUROC); 2,000-replicate paired bootstrap resampling targets (clusters) on fixed OOF predictions; no refitting inside the bootstrap. Bootstrap p-values are floored at 1/2000 = 0.0005. Brier/ECE differences are signed so that positive = first model better.
- Brier and ECE computed on Platt-calibrated probabilities (primary) and reported for raw / isotonic as well.
- Ours = Random forest (300 trees, min_samples_leaf=5) on Minikel genetics (OTG + OMIM/Genebass/PICCOLO) + gnomAD/Open Targets gene-level constraint & tractability + Open Targets 26.12 association + STRING/Reactome network features + smoothed indication target encoding. The indication prior is the smoothed success rate of the same indication among OTHER targets in the training folds.

## Main results: strict target-grouped CV

| Model | AUROC [95% CI] | AUPRC [95% CI] | Brier (Platt) | ECE (Platt) | Top-10% precision (lift) | Top-20% precision (lift) | Metabolic AUROC | Cardiac AUROC |
|---|---|---|---|---|---|---|---|---|
| Prevalence prior | 0.5003 [0.448, 0.555] | 0.4786 [0.423, 0.544] | 0.2497 | 0.0000 | 0.370 (0.77x) | 0.462 (0.96x) | 0.518 | 0.487 |
| Minikel genetic-support score (otg_maxsim_l2g05) | 0.5510 [0.497, 0.603] | 0.5441 [0.477, 0.610] | 0.2486 | 0.0584 | 0.620 (1.28x) | 0.587 (1.22x) | 0.543 | 0.562 |
| Minikel L2G x similarity score (otg_max_prod) | 0.5554 [0.500, 0.606] | 0.5399 [0.476, 0.608] | 0.2503 | 0.0242 | 0.620 (1.28x) | 0.587 (1.22x) | 0.537 | 0.569 |
| Genetics-only: L2 logistic regression (Minikel OTG features) | 0.5110 [0.449, 0.569] | 0.5520 [0.481, 0.625] | 0.2495 | 0.0558 | 0.717 (1.49x) | 0.636 (1.32x) | 0.519 | 0.502 |
| Genetics-only: LightGBM (Minikel OTG features) | 0.5377 [0.484, 0.588] | 0.5484 [0.479, 0.623] | 0.2488 | 0.0162 | 0.685 (1.42x) | 0.598 (1.24x) | 0.577 | 0.514 |
| Genetics-only: HistGradientBoosting (Minikel OTG features) | 0.5504 [0.497, 0.602] | 0.5740 [0.504, 0.644] | 0.2476 | 0.0261 | 0.739 (1.53x) | 0.614 (1.27x) | 0.589 | 0.529 |
| Genetics-only: Random forest (Minikel OTG features) | 0.5527 [0.498, 0.604] | 0.5601 [0.492, 0.633] | 0.2473 | 0.0119 | 0.717 (1.49x) | 0.592 (1.23x) | 0.579 | 0.537 |
| Ablation: + OMIM / Genebass / PICCOLO genetics (HGB) | 0.5421 [0.489, 0.596] | 0.5549 [0.490, 0.625] | 0.2479 | 0.0420 | 0.674 (1.40x) | 0.647 (1.34x) | 0.619 | 0.497 |
| Ablation: + gnomAD constraint / tractability (HGB) | 0.5431 [0.492, 0.595] | 0.5471 [0.484, 0.617] | 0.2487 | 0.0321 | 0.609 (1.26x) | 0.603 (1.25x) | 0.583 | 0.521 |
| Ablation: + Open Targets 26.12 associations (HGB) | 0.5494 [0.499, 0.600] | 0.5584 [0.495, 0.624] | 0.2474 | 0.0201 | 0.663 (1.37x) | 0.625 (1.30x) | 0.594 | 0.521 |
| Ablation: STRING/Reactome network features only (HGB) | 0.6235 [0.579, 0.668] | 0.6039 [0.546, 0.667] | 0.2386 | 0.0314 | 0.696 (1.44x) | 0.663 (1.37x) | 0.725 | 0.547 |
| Ablation: all public features, no indication prior (HGB) | 0.6350 [0.591, 0.678] | 0.6085 [0.544, 0.674] | 0.2363 | 0.0293 | 0.750 (1.55x) | 0.620 (1.28x) | 0.753 | 0.546 |
| Ablation: all public features, no indication prior (HGB+LGBM+LR ensemble) | 0.6495 [0.607, 0.692] | 0.6216 [0.562, 0.685] | 0.2327 | 0.0261 | 0.717 (1.49x) | 0.668 (1.39x) | 0.763 | 0.565 |
| Ablation: indication success-rate prior only (target-encoded indication + area) | 0.6620 [0.622, 0.702] | 0.6375 [0.578, 0.698] | 0.2356 | 0.0714 | 0.717 (1.49x) | 0.717 (1.49x) | 0.680 | 0.651 |
| Ablation: genetics (OTG) + indication prior (HGB) | 0.6702 [0.624, 0.715] | 0.6302 [0.568, 0.695] | 0.2320 | 0.0444 | 0.761 (1.58x) | 0.690 (1.43x) | 0.721 | 0.638 |
| All public features + indication prior (logistic regression) | 0.6760 [0.634, 0.717] | 0.6423 [0.587, 0.698] | 0.2322 | 0.0497 | 0.728 (1.51x) | 0.674 (1.40x) | 0.750 | 0.623 |
| All public features + indication prior (HGB) | 0.6755 [0.633, 0.716] | 0.6450 [0.583, 0.707] | 0.2292 | 0.0511 | 0.739 (1.53x) | 0.674 (1.40x) | 0.763 | 0.612 |
| Ensemble (HGB+LGBM+LR): all public features + indication prior | 0.6842 [0.644, 0.724] | 0.6511 [0.595, 0.709] | 0.2257 | 0.0376 | 0.728 (1.51x) | 0.685 (1.42x) | 0.773 | 0.620 |
| **Ours: random forest on all public features + indication prior** | 0.6890 [0.645, 0.730] | 0.6747 [0.618, 0.731] | 0.2238 | 0.0282 | 0.772 (1.60x) | 0.712 (1.48x) | 0.766 | 0.627 |

Primary genetics-only baseline = **Minikel L2G x similarity score (otg_max_prod)** (highest target-grouped AUROC among the genetics-only baselines).

## Paired comparisons under strict target-grouped CV (all pairs)

| Comparison | DeLong p (AUROC) | dAUROC [95% CI], boot p | dAUPRC [95% CI], boot p | Brier improvement [95% CI], boot p | dTop-10% precision, boot p | dTop-20% precision, boot p |
|---|---|---|---|---|---|---|
| Ours vs best genetics-only score | 1.8e-09 | +0.1336 [+0.076, +0.194], p=0.0005 | +0.1348 [+0.084, +0.190], p=0.0005 | +0.0265 [+0.016, +0.036], p=0.0005 | +0.1522 [+0.045, +0.290], p=0.01 | +0.1250 [+0.036, +0.226], p=0.012 |
| Ours vs genetics-only random forest | 1.5e-10 | +0.1362 [+0.085, +0.193], p=0.0005 | +0.1146 [+0.064, +0.168], p=0.0005 | +0.0235 [+0.015, +0.032], p=0.0005 | +0.0543 [-0.034, +0.222], p=0.222 | +0.1196 [+0.021, +0.232], p=0.019 |
| Ours vs genetics-only HGB | 1.4e-10 | +0.1385 [+0.083, +0.194], p=0.0005 | +0.1007 [+0.049, +0.155], p=0.0005 | +0.0238 [+0.015, +0.033], p=0.0005 | +0.0326 [-0.067, +0.177], p=0.495 | +0.0978 [-0.010, +0.210], p=0.085 |
| Ours vs Minikel genetic-support score | 8.4e-10 | +0.1379 [+0.080, +0.199], p=0.0005 | +0.1306 [+0.077, +0.186], p=0.0005 | +0.0248 [+0.015, +0.034], p=0.0005 | +0.1522 [+0.042, +0.310], p=0.006 | +0.1250 [+0.044, +0.222], p=0.007 |
| Ours vs indication prior only | 0.13 | +0.0269 [-0.016, +0.070], p=0.238 | +0.0372 [-0.013, +0.087], p=0.142 | +0.0118 [+0.004, +0.020], p=0.009 | +0.0543 [-0.050, +0.172], p=0.328 | -0.0054 [-0.091, +0.076], p=0.975 |
| Ours vs genetics + indication prior | 0.21 | +0.0188 [-0.018, +0.055], p=0.32 | +0.0445 [+0.004, +0.084], p=0.037 | +0.0082 [+0.001, +0.016], p=0.034 | +0.0109 [-0.074, +0.167], p=0.585 | +0.0217 [-0.051, +0.110], p=0.529 |
| Ours vs all public features, no indication prior (ensemble) | 0.00029 | +0.0395 [+0.014, +0.065], p=0.008 | +0.0531 [+0.024, +0.079], p=0.0005 | +0.0089 [+0.003, +0.014], p=0.005 | +0.0543 [-0.023, +0.147], p=0.246 | +0.0435 [-0.022, +0.114], p=0.243 |
| Ours vs all public features, no indication prior (HGB) | 5e-07 | +0.0539 [+0.027, +0.078], p=0.0005 | +0.0662 [+0.034, +0.097], p=0.0005 | +0.0125 [+0.007, +0.018], p=0.0005 | +0.0217 [-0.044, +0.152], p=0.408 | +0.0924 [+0.000, +0.152], p=0.064 |
| Ours vs ensemble with same features | 0.59 | +0.0048 [-0.017, +0.026], p=0.689 | +0.0236 [-0.001, +0.047], p=0.059 | +0.0019 [-0.003, +0.007], p=0.461 | +0.0435 [-0.034, +0.120], p=0.369 | +0.0272 [-0.034, +0.089], p=0.449 |
| All public features, no indication prior (ensemble) vs best genetics-only score | 8.3e-05 | +0.0941 [+0.037, +0.159], p=0.001 | +0.0816 [+0.027, +0.142], p=0.004 | +0.0177 [+0.010, +0.025], p=0.0005 | +0.0978 [-0.031, +0.236], p=0.148 | +0.0815 [-0.006, +0.182], p=0.095 |
| Network features only vs best genetics-only score | 0.0091 | +0.0681 [-0.000, +0.141], p=0.052 | +0.0640 [+0.003, +0.125], p=0.043 | +0.0117 [+0.005, +0.018], p=0.001 | +0.0761 [-0.052, +0.216], p=0.264 | +0.0761 [-0.033, +0.180], p=0.222 |
| Indication prior only vs best genetics-only score | 0.00012 | +0.1067 [+0.035, +0.181], p=0.002 | +0.0975 [+0.028, +0.171], p=0.007 | +0.0147 [+0.009, +0.020], p=0.0005 | +0.0978 [-0.042, +0.250], p=0.203 | +0.1304 [+0.021, +0.247], p=0.018 |

### Subsets (AUROC difference, target-cluster bootstrap p)

- abl_rf_ALL_indTE vs base_score_l2gprod: metabolic +0.2282 (p=0.0005); cardiac +0.0580 (p=0.089, DeLong p=0.0348)
- abl_rf_ALL_indTE vs base_rf_OTG: metabolic +0.1866 (p=0.0005); cardiac +0.0897 (p=0.002, DeLong p=0.00105)
- abl_rf_ALL_indTE vs abl_hgb_indTE_only: metabolic +0.0859 (p=0.004); cardiac -0.0242 (p=0.4, DeLong p=0.292)
- ours_ens_ALL_noTE vs base_score_l2gprod: metabolic +0.2257 (p=0.0005); cardiac -0.0041 (p=0.954, DeLong p=0.892)

## Leakage diagnostic

| Model | Naive random 5-fold | Indication-grouped 5-fold | Target-grouped 5-fold (strict) |
|---|---|---|---|
| Genetics-only random forest | 0.7093 | 0.7032 | 0.5527 |
| Genetics-only HGB | 0.6865 | 0.6767 | 0.5504 |
| Indication prior only | 0.6466 | 0.4578 | 0.6620 |
| All public features + indication prior (HGB) | 0.7758 | 0.7107 | 0.6755 |
| Ensemble + indication prior | 0.7721 | 0.7134 | 0.6842 |
| All public features, no indication prior (ensemble) | n/a | 0.7135 | 0.6495 |
| All public features, no indication prior (HGB) | n/a | 0.7098 | 0.6350 |

- Random CV inflates the genetics-only random forest from 0.553 (target-grouped) to 0.709 because rows sharing a target (target-level genetic features and correlated outcomes) land in both train and test. Indication-grouped CV shows the same inflation (0.703) because it still lets the same target cross folds.
- The indication-prior-only model drops to AUROC 0.458 under indication-grouped CV, because a held-out indication has no training rows to estimate its success rate from. Under target-grouped CV it scores 0.662, i.e. it uses the outcomes of other targets in the same indication.
- A fully target-AND-indication-disjoint split is not usable here: the target-indication bipartite graph has one giant connected component covering 868 of 918 pairs (33 components total).

## Interpretation and honest caveats

1. **Ours beats the genetics-only baseline clearly and significantly** under strict target-grouped CV (see table). The gain holds for AUROC, AUPRC, Brier score and top-10%/20% precision.
2. **Most of that gain comes from the indication success-rate prior, not from target biology.** The indication-prior-only model already reaches AUROC 0.662, and Ours minus indication-prior-only is small and not significant overall (+0.027 AUROC, bootstrap p=0.24, DeLong p=0.13). The extra features do help significantly within metabolic pairs (+0.086 AUROC, p=0.004) and improve Brier score (p=0.009).
3. Without the indication prior, all public features combined (ensemble) still beat the genetics-only baseline overall (0.650 vs 0.555, p=0.001), driven by metabolic pairs; in cardiac pairs the no-prior feature model does not beat genetics (AUROC difference -0.004). Network features (STRING/Reactome) carry most of that signal; adding OMIM/Genebass/PICCOLO, gnomAD constraint or Open Targets 26.12 on top of the Minikel OTG genetics does not improve AUROC (0.54-0.55).
4. In cardiac pairs, Ours vs the best genetics-only score is +0.058 AUROC with bootstrap p=0.089 (DeLong p=0.035): a weaker, borderline result.
5. The indication prior is legitimate only for the use case "new target for an indication that already has trial history". For entirely new indications it is unavailable (see indication-grouped result).
6. Temporal caveat: network and Open Targets 26.12 features come from current database releases, while the trial outcomes are historical, so some features may post-date the outcomes. The Minikel genetics features come from the paper's snapshot.
7. Model choice: the random forest was the best of the previously explored candidates on this same benchmark, so its headline AUROC may be slightly optimistic; the HGB (0.676) and ensemble (0.684) variants with identical features give the same conclusion.
8. insitro's unpublished filtered subset (301 metabolic + 339 cardiac pairs) could not be reconstructed verbatim; results are on the full public cohort.

## Files

- `results/results.json`: all metrics, CIs, paired tests, leakage diagnostics. `results/oof_predictions.tsv`: averaged OOF predictions.
- `figures/roc_pr_calibration.png`, `figures/ablation_and_leakage.png`, `figures/architecture_flowchart.png` (300 DPI).
- Reproduce: `python scripts/06_final_benchmark.py NAME SCHEME` for each model/scheme, then `python scripts/07_report.py` and `python scripts/08_write_results_md.py`.
