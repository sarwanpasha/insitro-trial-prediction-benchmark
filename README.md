# Leakage-free benchmark of clinical trial success prediction

A public, leakage-controlled benchmark of Phase II -> III clinical trial success prediction, built in response to insitro's post ["Methods: Benchmarking Clinical Trial Success Prediction"](https://deepphenotype.substack.com/p/methods-benchmarking-clinical-trial) by Daphne Koller. The cohort and the genetics baseline come from the public release of [Minikel et al. 2024, *Refining the impact of genetic evidence on clinical success*, Nature 629:624-629](https://github.com/ericminikel/genetic_support).

The central question is whether public, non-proprietary features beyond the Minikel genetics features improve prediction of Phase II -> III success when evaluation is **strictly target-grouped**, so that no gene target appears in both training and test folds.

## Pipeline

![Architecture flowchart](figures/architecture_flowchart.png)

Public feature blocks (Minikel genetic support, OMIM/Genebass/PICCOLO, gnomAD constraint and tractability, Open Targets 26.12 associations, STRING/Reactome network features, and the indication) feed training-fold median imputation and a smoothed indication success-rate prior. A random forest (primary model) or comparator models produce probabilities that are calibrated inside each fold with Platt scaling, and all metrics and paired tests are computed on target-grouped out-of-fold predictions.

## Data

- 918 target-indication pairs, 443 successes (prevalence 0.483), 402 targets, 137 indications.
- Metabolic: 359 pairs (170 successes); cardiovascular: 561 pairs (275 successes).
- Outcome: `succ_2_3` (Phase II -> III success) from the Minikel et al. 2024 public target-indication table, restricted to metabolic or cardiovascular indications.
- insitro's post describes a filtered subset (301 metabolic and 339 cardiac pairs). That subset is not public and cannot be reconstructed exactly, so this benchmark uses the full public cohort.
- The analysis table is included as `data/processed/features_all.tsv` (see `data/README.md`).

## Evaluation protocol

- **Primary:** strict target-grouped (gene) 5-fold cross-validation, repeated 5 times (seeds 0-4); out-of-fold predictions averaged over repeats.
- **Leakage diagnostics:** naive random stratified 5-fold CV and indication-grouped 5-fold CV.
- Indication target encoding, median imputation, model fitting and Platt/isotonic calibration use outer-training folds only; encoding and calibration use inner cross-validation within the outer-training fold.
- Significance: paired DeLong test (AUROC) and a 2,000-resample paired bootstrap that resamples targets, on fixed out-of-fold predictions (no refitting inside the bootstrap).
- Brier score and ECE are computed on Platt-calibrated probabilities.

## Main results (strict target-grouped CV)

![ROC, precision-recall and calibration](figures/roc_pr_calibration.png)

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

**Summary.** Our model (random forest on all public features plus the indication prior) reaches AUROC 0.689 versus 0.555 for the best genetics-only baseline (AUROC +0.134, DeLong p = 1.8e-9, bootstrap p = 0.0005), with AUPRC 0.675 versus 0.540 and a lower Brier score (0.224 versus 0.250).

## Paired comparisons and ablations

![Ablation and leakage diagnostic](figures/ablation_and_leakage.png)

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

<!-- zero-shot:start -->
## Zero-Shot Evaluation (No Clinical Trial Training)

insitro's benchmark is **zero-shot**: models are built without any reference to clinical trial results and then evaluated on the target-indication pairs. The supervised track above is different: it trains on Phase II -> III outcomes under target-grouped cross-validation. This section adds a strictly zero-shot track so that comparisons match the zero-shot protocol.

**Definition.** A score is zero-shot if the outcome (`succ_2_3`, column `y`) is never used to build, scale, weight, orient or calibrate it. In `src/zero_shot.py`:

- every feature direction is fixed **a priori** from domain biology (stronger or more similar human genetic association, stronger constraint, tractable target class and genetically supported network neighbours are scored as positive evidence);
- composite weights are fixed a priori (one equal vote per evidence pillar) or estimated from the feature matrix alone (whitening uses the pillar correlation matrix of the features, never the labels);
- no calibration is fitted, because zero-shot scores are ranking scores;
- labels are read only after all scores exist, and only to compute metrics.

The unit tests in `tests/test_zero_shot.py` check that the scoring functions accept only the feature table, that permuting the outcome (and `ccat`) leaves every zero-shot score unchanged, and that no clinical-trial, ChEMBL or indication-history column enters the scores.

### Feature leakage audit

All 160 columns of `data/processed/features_all.tsv` were audited (123 allowed, 27 excluded, 9 identifiers or cohort descriptors, 1 label). The full per-column audit is in `results/zero_shot_feature_audit.tsv`.

| Column(s) | Status | Source | Reason |
|---|---|---|---|
| `y` | label | Minikel et al. 2024 release (succ_2_3) | Outcome (Phase II -> III success). Used only to compute metrics. |
| `ccat` | excluded | Minikel et al. 2024 release (combined clinical development phase) | Clinical-trial development status of the target-indication pair (Phase II / Phase III / Launched). It is a direct function of the outcome: Phase II = failure, Phase III or Launched = success. Direct label leakage. |
| `orphan` | excluded | Minikel et al. 2024 release (indication orphan flag) | Indication-level flag kept out as a conservative choice: it is not biological evidence for the target, and orphan indications differ in trial and regulatory history. |
| `otg_best_year`, `otg_best_absbeta`, `otg_best_maf`, `otg_max_absbeta_sim08`, `otg_min_maf_sim08` | excluded | Minikel et al. 2024 release (OTG association properties) | Association metadata (publication year, effect size, allele frequency) without an a priori monotone relationship to trial success. |
| `omim_any_lof` | excluded | Minikel et al. 2024 release (OMIM) | Constant (all zeros) in this cohort. |
| `has_otg` | excluded | Minikel et al. 2024 release | Indicator of any OTG association row; redundant with the OTG genetic-support scores. |
| `ot_target_class` | excluded | Open Targets 26.12 target annotation | Categorical target-class annotation; the numeric tractability / target-class gene lists (gl_*) are used instead. |
| `ot26_mapped` | excluded | Open Targets 26.12 disease mapping | Indicator that the indication MeSH term maps to an Open Targets disease; a mapping artifact, not evidence. |
| 12 columns: `net_otg_sharedtrait_n`, `net_otg_sharedtrait_max`, `net_otg_sharedtrait_top5mean`, ... (full list in `results/zero_shot_feature_audit.tsv`) | excluded | Minikel et al. 2024 release (shared associated traits) | Neighbourhood defined by shared GWAS/OMIM trait associations rather than a molecular network (STRING/Reactome); excluded to keep the network pillar molecular. |
| `otg_ind_n_genes_supp08`, `otg_ind_n_genes_supp05`, `all_ind_n_genes_supp08`, `all_ind_n_genes_supp05` | excluded | Minikel et al. 2024 release (indication-level gene counts) | Indication-level counts (how many genes are genetically supported for the indication). Indication-level properties can proxy indication trial history, so they are excluded. |
| `ti_uid`, `gene`, `indication_mesh_id`, `indication_mesh_term`, `ensg` | id | Minikel et al. 2024 release | Identifier. |
| `area`, `is_metabolic`, `is_cardiac` | id | Minikel et al. 2024 release (indication areas) | Cohort descriptor; used only to define the Metabolic and Cardiac evaluation subsets. |
| `genetic_insight` | id | Minikel et al. 2024 release (indication table) | Indication-level descriptor of which genetic evidence types exist; not scored. |
| 38 columns: `otg_n`, `otg_max_sim`, `otg_max_share`, ... (full list in `results/zero_shot_feature_audit.tsv`) | allowed | Minikel et al. 2024 genetic-support snapshot (Open Targets Genetics GWAS/L2G, OMIM, Genebass, PICCOLO) | Human genetic evidence linking the target to the indication; no clinical-trial or drug information. |
| `loeuf`, `oe_lof`, `lof_z`, `oe_mis`, `mis_z`, `oe_syn` | allowed | Open Targets 26.12 target constraint (gnomAD) | Gene-level population constraint; no disease or drug information. |
| 9 columns: `gl_ab_tractable`, `gl_sm_tractable`, `gl_enzymes`, ... (full list in `results/zero_shot_feature_audit.tsv`) | allowed | Minikel et al. 2024 release gene lists (tractability / target class) | Gene-level tractability and target-class membership; no indication-specific drug or trial information. |
| 19 columns: `ot26_gwas_credible_sets_direct`, `ot26_gwas_credible_sets_anc`, `ot26_gene_burden_direct`, ... (full list in `results/zero_shot_feature_audit.tsv`) | allowed | Open Targets 26.12 association by datasource, genetic datasources only | Genetic datasource association score (GWAS credible sets, gene burden, EVA, Genomics England, Orphanet, Gene2Phenotype, ClinGen, UniProt variants). Clinical precedence (ChEMBL known drugs) and literature (Europe PMC) datasources were never extracted. |
| `gb_n`, `gb_max_score`, `gb_lof_protect` | allowed | Open Targets 26.12 gene-burden evidence | Gene-burden genetic evidence for the indication; no drug or trial information. |
| 48 columns: `net_otg_string400_n`, `net_otg_string400_max`, `net_otg_string400_top5mean`, ... (full list in `results/zero_shot_feature_audit.tsv`) | allowed | STRING v12.0 / Reactome + Minikel et al. 2024 genetic support of network neighbours | Guilt-by-association genetic support of STRING interaction partners or Reactome pathway co-members; no drug or trial information. |

Key points:

- **`ccat` is direct label leakage.** It is the combined clinical development phase of the target-indication pair (Phase II / Phase III / Launched) and is an exact function of the outcome: Phase II means failure and Phase III or Launched means success for every pair in this cohort. It was never used by the supervised models, and it is excluded from the zero-shot track.
- **No ChEMBL / known-drug / clinical-precedence columns exist in the table.** The Open Targets 26.12 extraction kept only genetic datasources (GWAS credible sets, gene burden, EVA, Genomics England, Orphanet, Gene2Phenotype, ClinGen, UniProt variants); clinical precedence (ChEMBL) and Europe PMC literature were deliberately not extracted.
- **Indication-level counts** of genetically supported genes (`otg_ind_*`, `all_ind_*`) and the `orphan` flag are excluded as a conservative choice, because indication-level properties can proxy indication trial history.
- **Temporal caveat.** The Minikel et al. 2024 features come from that paper's snapshot. gnomAD constraint, Open Targets 26.12 genetic associations (release 26.12) and the STRING v12.0 / Reactome networks are current database releases, while the trial outcomes are historical, so some evidence may post-date the outcomes or reflect genes that became well studied after successful programs. The **Minikel snapshot only** fusion avoids post-2024 database features entirely.

### Zero-shot scores

- **Single non-clinical sources:** Minikel `otg_maxsim_l2g05` and `otg_max_prod`, OMIM/Mendelian, Genebass, PICCOLO, gnomAD constraint (-LOEUF), small-molecule tractability, Open Targets 26.12 genetic association, STRING network support and Reactome pathway support.
- **Minikel snapshot only fusion:** domain-balanced rank average of five pillars (OTG GWAS support, OMIM, Genebass, PICCOLO, tractability), with no post-2024 database features.
- **Minikel snapshot + network fusion:** the same plus STRING and Reactome network-support pillars.
- **Full non-clinical fusion:** all pillars above plus gnomAD constraint and Open Targets 26.12 genetic associations, combined either by domain-balanced rank average or by unsupervised whitened rank fusion.

![Zero-shot vs supervised comparison](figures/zero_shot_comparison.png)

| Score | Track | Overall AUROC [95% CI] | Metabolic AUROC [95% CI] | Cardiac AUROC [95% CI] | Overall AUPRC | Overall top-10% precision (lift) | Overall top-20% precision (lift) |
|---|---|---|---|---|---|---|---|
| Minikel genetic-support score (otg_maxsim_l2g05) | Zero-shot, single source | 0.551 [0.497, 0.603] | 0.543 [0.464, 0.614] | 0.562 [0.492, 0.633] | 0.544 | 0.620 (1.28x) | 0.587 (1.22x) |
| **Minikel L2G x similarity score (otg_max_prod)** | Zero-shot, single source | 0.555 [0.500, 0.606] | 0.537 [0.457, 0.608] | 0.569 [0.499, 0.638] | 0.540 | 0.620 (1.28x) | 0.587 (1.22x) |
| OMIM / Mendelian similarity (omim_max_sim) | Zero-shot, single source | 0.545 [0.496, 0.594] | 0.586 [0.522, 0.668] | 0.519 [0.454, 0.582] | 0.538 | 0.620 (1.28x) | 0.525 (1.09x) |
| Genebass similarity (genebass_max_sim) | Zero-shot, single source | 0.521 [0.475, 0.566] | 0.589 [0.520, 0.652] | 0.473 [0.417, 0.531] | 0.508 | 0.557 (1.15x) | 0.522 (1.08x) |
| PICCOLO similarity (piccolo_max_sim) | Zero-shot, single source | 0.523 [0.472, 0.572] | 0.535 [0.463, 0.603] | 0.514 [0.445, 0.578] | 0.529 | 0.630 (1.31x) | 0.542 (1.12x) |
| gnomAD constraint (-LOEUF) | Zero-shot, single source | 0.484 [0.431, 0.539] | 0.478 [0.405, 0.550] | 0.490 [0.419, 0.559] | 0.469 | 0.446 (0.92x) | 0.446 (0.92x) |
| Small-molecule tractability (gl_sm_tractable) | Zero-shot, single source | 0.525 [0.503, 0.547] | 0.509 [0.477, 0.540] | 0.534 [0.508, 0.562] | 0.495 | 0.491 (1.02x) | 0.493 (1.02x) |
| Open Targets 26.12 genetic association (ot26_gen_anc_max) | Zero-shot, single source | 0.562 [0.518, 0.603] | 0.561 [0.502, 0.621] | 0.565 [0.509, 0.620] | 0.568 | 0.728 (1.51x) | 0.636 (1.32x) |
| STRING network support (net_all_string700_top5mean) | Zero-shot, single source | 0.544 [0.499, 0.584] | 0.537 [0.461, 0.610] | 0.554 [0.500, 0.604] | 0.510 | 0.517 (1.07x) | 0.509 (1.05x) |
| Reactome pathway support (net_all_reactome_top5mean) | Zero-shot, single source | 0.460 [0.417, 0.505] | 0.404 [0.344, 0.465] | 0.489 [0.438, 0.542] | 0.448 | 0.397 (0.82x) | 0.399 (0.83x) |
| Zero-shot fusion, Minikel snapshot only (domain-balanced rank average) | Zero-shot fusion | 0.571 [0.513, 0.625] | 0.602 [0.524, 0.674] | 0.549 [0.473, 0.623] | 0.542 | 0.554 (1.15x) | 0.598 (1.24x) |
| Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average) | Zero-shot fusion | 0.548 [0.494, 0.597] | 0.557 [0.486, 0.630] | 0.552 [0.483, 0.615] | 0.533 | 0.565 (1.17x) | 0.592 (1.23x) |
| Zero-shot fusion, full non-clinical (domain-balanced rank average) | Zero-shot fusion | 0.548 [0.494, 0.598] | 0.562 [0.487, 0.635] | 0.547 [0.478, 0.613] | 0.535 | 0.576 (1.19x) | 0.538 (1.11x) |
| Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion) | Zero-shot fusion | 0.549 [0.494, 0.599] | 0.558 [0.488, 0.629] | 0.552 [0.481, 0.619] | 0.528 | 0.565 (1.17x) | 0.522 (1.08x) |
| Supervised target-grouped CV: all public features, no indication prior (ensemble) | Supervised target-grouped CV | 0.649 [0.607, 0.692] | 0.763 [0.712, 0.814] | 0.565 [0.502, 0.625] | 0.622 | 0.717 (1.49x) | 0.668 (1.39x) |
| Supervised target-grouped CV: all public features + indication prior (random forest) | Supervised target-grouped CV | 0.689 [0.645, 0.730] | 0.766 [0.702, 0.826] | 0.627 [0.572, 0.679] | 0.675 | 0.772 (1.60x) | 0.712 (1.48x) |

Top-fraction precision uses random tie-breaking averaged over 200 draws, because zero-shot scores are heavily tied; the reference baseline reproduces its published top-10% precision of 0.620. Confidence intervals are 2,000-resample bootstrap intervals that resample gene targets.

### Paired comparisons against the Minikel L2G x similarity baseline (otg_max_prod, overall AUROC 0.555)

| Score vs Minikel otg_max_prod | Overall dAUROC [95% CI], bootstrap p, DeLong p | Metabolic dAUROC [95% CI], bootstrap p, DeLong p | Cardiac dAUROC [95% CI], bootstrap p, DeLong p |
|---|---|---|---|
| Minikel genetic-support score (otg_maxsim_l2g05) | -0.004 [-0.021, +0.014], p=0.638, DeLong p=0.552 | +0.006 [-0.017, +0.030], p=0.65, DeLong p=0.638 | -0.008 [-0.031, +0.017], p=0.546, DeLong p=0.414 |
| OMIM / Mendelian similarity (omim_max_sim) | -0.011 [-0.079, +0.060], p=0.808, DeLong p=0.653 | +0.049 [-0.048, +0.169], p=0.342, DeLong p=0.215 | -0.050 [-0.139, +0.035], p=0.255, DeLong p=0.0953 |
| Genebass similarity (genebass_max_sim) | -0.035 [-0.091, +0.024], p=0.25, DeLong p=0.0981 | +0.052 [-0.022, +0.126], p=0.17, DeLong p=0.0764 | -0.096 [-0.173, -0.013], p=0.03, DeLong p=9.1e-04 |
| PICCOLO similarity (piccolo_max_sim) | -0.032 [-0.092, +0.027], p=0.27, DeLong p=0.125 | -0.002 [-0.088, +0.082], p=0.974, DeLong p=0.948 | -0.055 [-0.128, +0.018], p=0.141, DeLong p=0.0306 |
| gnomAD constraint (-LOEUF) | -0.071 [-0.141, +0.003], p=0.059, DeLong p=0.00455 | -0.059 [-0.153, +0.036], p=0.237, DeLong p=0.15 | -0.079 [-0.172, +0.018], p=0.106, DeLong p=0.012 |
| Small-molecule tractability (gl_sm_tractable) | -0.031 [-0.085, +0.026], p=0.286, DeLong p=0.128 | -0.029 [-0.107, +0.053], p=0.488, DeLong p=0.381 | -0.035 [-0.109, +0.042], p=0.369, DeLong p=0.178 |
| Open Targets 26.12 genetic association (ot26_gen_anc_max) | +0.007 [-0.038, +0.057], p=0.782, DeLong p=0.74 | +0.024 [-0.060, +0.119], p=0.586, DeLong p=0.529 | -0.004 [-0.059, +0.052], p=0.88, DeLong p=0.858 |
| STRING network support (net_all_string700_top5mean) | -0.012 [-0.066, +0.043], p=0.717, DeLong p=0.599 | -0.001 [-0.068, +0.074], p=0.973, DeLong p=0.984 | -0.015 [-0.094, +0.064], p=0.734, DeLong p=0.62 |
| Reactome pathway support (net_all_reactome_top5mean) | -0.095 [-0.155, -0.035], p=0.002, DeLong p=5.9e-05 | -0.133 [-0.207, -0.054], p=0.001, DeLong p=9.4e-05 | -0.081 [-0.166, +0.007], p=0.068, DeLong p=0.013 |
| Zero-shot fusion, Minikel snapshot only (domain-balanced rank average) | +0.016 [-0.027, +0.057], p=0.457, DeLong p=0.292 | +0.064 [+0.009, +0.127], p=0.02, DeLong p=0.00422 | -0.020 [-0.076, +0.032], p=0.472, DeLong p=0.316 |
| Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average) | -0.007 [-0.048, +0.034], p=0.756, DeLong p=0.668 | +0.020 [-0.029, +0.074], p=0.452, DeLong p=0.363 | -0.017 [-0.079, +0.040], p=0.559, DeLong p=0.436 |
| Zero-shot fusion, full non-clinical (domain-balanced rank average) | -0.008 [-0.049, +0.034], p=0.717, DeLong p=0.629 | +0.025 [-0.023, +0.078], p=0.333, DeLong p=0.295 | -0.023 [-0.083, +0.034], p=0.442, DeLong p=0.302 |
| Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion) | -0.006 [-0.053, +0.039], p=0.813, DeLong p=0.724 | +0.021 [-0.036, +0.083], p=0.5, DeLong p=0.441 | -0.017 [-0.086, +0.047], p=0.611, DeLong p=0.484 |
| Supervised target-grouped CV: all public features, no indication prior (ensemble) | +0.094 [+0.037, +0.159], p=0.001, DeLong p=8.3e-05 | +0.226 [+0.134, +0.325], p=5.0e-04, DeLong p=1.3e-09 | -0.004 [-0.081, +0.072], p=0.954, DeLong p=0.892 |
| Supervised target-grouped CV: all public features + indication prior (random forest) | +0.134 [+0.076, +0.194], p=5.0e-04, DeLong p=1.8e-09 | +0.228 [+0.135, +0.329], p=5.0e-04, DeLong p=2.5e-10 | +0.058 [-0.007, +0.127], p=0.089, DeLong p=0.0348 |

### AUPRC and top-fraction precision by subset

| Score | Subset | n | AUPRC [95% CI] | Top-10% precision (lift) | Top-20% precision (lift) |
|---|---|---|---|---|---|
| Minikel genetic-support score (otg_maxsim_l2g05) | overall | 918 | 0.544 [0.477, 0.610] | 0.620 (1.28x) | 0.587 (1.22x) |
| Minikel genetic-support score (otg_maxsim_l2g05) | metabolic | 359 | 0.548 [0.447, 0.641] | 0.717 (1.51x) | 0.611 (1.29x) |
| Minikel genetic-support score (otg_maxsim_l2g05) | cardiac | 561 | 0.551 [0.468, 0.640] | 0.579 (1.18x) | 0.625 (1.28x) |
| Minikel L2G x similarity score (otg_max_prod) | overall | 918 | 0.540 [0.476, 0.608] | 0.620 (1.28x) | 0.587 (1.22x) |
| Minikel L2G x similarity score (otg_max_prod) | metabolic | 359 | 0.531 [0.435, 0.623] | 0.611 (1.29x) | 0.611 (1.29x) |
| Minikel L2G x similarity score (otg_max_prod) | cardiac | 561 | 0.554 [0.475, 0.646] | 0.607 (1.24x) | 0.589 (1.20x) |
| OMIM / Mendelian similarity (omim_max_sim) | overall | 918 | 0.538 [0.484, 0.594] | 0.620 (1.28x) | 0.525 (1.09x) |
| OMIM / Mendelian similarity (omim_max_sim) | metabolic | 359 | 0.595 [0.518, 0.675] | 0.833 (1.76x) | 0.681 (1.44x) |
| OMIM / Mendelian similarity (omim_max_sim) | cardiac | 561 | 0.490 [0.421, 0.570] | 0.429 (0.87x) | 0.485 (0.99x) |
| Genebass similarity (genebass_max_sim) | overall | 918 | 0.508 [0.449, 0.573] | 0.557 (1.15x) | 0.522 (1.08x) |
| Genebass similarity (genebass_max_sim) | metabolic | 359 | 0.542 [0.447, 0.641] | 0.667 (1.41x) | 0.611 (1.29x) |
| Genebass similarity (genebass_max_sim) | cardiac | 561 | 0.476 [0.413, 0.549] | 0.357 (0.73x) | 0.429 (0.88x) |
| PICCOLO similarity (piccolo_max_sim) | overall | 918 | 0.529 [0.467, 0.590] | 0.630 (1.31x) | 0.542 (1.12x) |
| PICCOLO similarity (piccolo_max_sim) | metabolic | 359 | 0.553 [0.460, 0.641] | 0.708 (1.50x) | 0.562 (1.19x) |
| PICCOLO similarity (piccolo_max_sim) | cardiac | 561 | 0.510 [0.436, 0.595] | 0.571 (1.17x) | 0.536 (1.09x) |
| gnomAD constraint (-LOEUF) | overall | 918 | 0.469 [0.411, 0.541] | 0.446 (0.92x) | 0.446 (0.92x) |
| gnomAD constraint (-LOEUF) | metabolic | 359 | 0.468 [0.390, 0.560] | 0.389 (0.82x) | 0.431 (0.91x) |
| gnomAD constraint (-LOEUF) | cardiac | 561 | 0.481 [0.404, 0.574] | 0.446 (0.91x) | 0.435 (0.89x) |
| Small-molecule tractability (gl_sm_tractable) | overall | 918 | 0.495 [0.445, 0.546] | 0.491 (1.02x) | 0.493 (1.02x) |
| Small-molecule tractability (gl_sm_tractable) | metabolic | 359 | 0.478 [0.406, 0.547] | 0.473 (1.00x) | 0.472 (1.00x) |
| Small-molecule tractability (gl_sm_tractable) | cardiac | 561 | 0.508 [0.443, 0.571] | 0.509 (1.04x) | 0.507 (1.03x) |
| Open Targets 26.12 genetic association (ot26_gen_anc_max) | overall | 918 | 0.568 [0.509, 0.625] | 0.728 (1.51x) | 0.636 (1.32x) |
| Open Targets 26.12 genetic association (ot26_gen_anc_max) | metabolic | 359 | 0.590 [0.513, 0.663] | 0.806 (1.70x) | 0.648 (1.37x) |
| Open Targets 26.12 genetic association (ot26_gen_anc_max) | cardiac | 561 | 0.560 [0.480, 0.640] | 0.732 (1.49x) | 0.616 (1.26x) |
| STRING network support (net_all_string700_top5mean) | overall | 918 | 0.510 [0.449, 0.573] | 0.517 (1.07x) | 0.509 (1.05x) |
| STRING network support (net_all_string700_top5mean) | metabolic | 359 | 0.495 [0.406, 0.585] | 0.494 (1.04x) | 0.495 (1.05x) |
| STRING network support (net_all_string700_top5mean) | cardiac | 561 | 0.535 [0.449, 0.621] | 0.536 (1.09x) | 0.562 (1.15x) |
| Reactome pathway support (net_all_reactome_top5mean) | overall | 918 | 0.448 [0.397, 0.502] | 0.397 (0.82x) | 0.399 (0.83x) |
| Reactome pathway support (net_all_reactome_top5mean) | metabolic | 359 | 0.413 [0.339, 0.488] | 0.369 (0.78x) | 0.368 (0.78x) |
| Reactome pathway support (net_all_reactome_top5mean) | cardiac | 561 | 0.478 [0.409, 0.552] | 0.445 (0.91x) | 0.448 (0.91x) |
| Zero-shot fusion, Minikel snapshot only (domain-balanced rank average) | overall | 918 | 0.542 [0.473, 0.618] | 0.554 (1.15x) | 0.598 (1.24x) |
| Zero-shot fusion, Minikel snapshot only (domain-balanced rank average) | metabolic | 359 | 0.560 [0.470, 0.653] | 0.528 (1.11x) | 0.597 (1.26x) |
| Zero-shot fusion, Minikel snapshot only (domain-balanced rank average) | cardiac | 561 | 0.534 [0.444, 0.639] | 0.536 (1.09x) | 0.589 (1.20x) |
| Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average) | overall | 918 | 0.533 [0.465, 0.604] | 0.565 (1.17x) | 0.592 (1.23x) |
| Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average) | metabolic | 359 | 0.547 [0.452, 0.645] | 0.611 (1.29x) | 0.611 (1.29x) |
| Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average) | cardiac | 561 | 0.531 [0.449, 0.629] | 0.554 (1.13x) | 0.554 (1.13x) |
| Zero-shot fusion, full non-clinical (domain-balanced rank average) | overall | 918 | 0.535 [0.467, 0.609] | 0.576 (1.19x) | 0.538 (1.11x) |
| Zero-shot fusion, full non-clinical (domain-balanced rank average) | metabolic | 359 | 0.551 [0.459, 0.644] | 0.694 (1.47x) | 0.569 (1.20x) |
| Zero-shot fusion, full non-clinical (domain-balanced rank average) | cardiac | 561 | 0.532 [0.448, 0.629] | 0.571 (1.17x) | 0.536 (1.09x) |
| Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion) | overall | 918 | 0.528 [0.461, 0.604] | 0.565 (1.17x) | 0.522 (1.08x) |
| Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion) | metabolic | 359 | 0.540 [0.453, 0.634] | 0.611 (1.29x) | 0.542 (1.14x) |
| Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion) | cardiac | 561 | 0.530 [0.446, 0.629] | 0.554 (1.13x) | 0.536 (1.09x) |
| Supervised target-grouped CV: all public features, no indication prior (ensemble) | overall | 918 | 0.622 [0.562, 0.685] | 0.717 (1.49x) | 0.668 (1.39x) |
| Supervised target-grouped CV: all public features, no indication prior (ensemble) | metabolic | 359 | 0.722 [0.649, 0.800] | 0.806 (1.70x) | 0.792 (1.67x) |
| Supervised target-grouped CV: all public features, no indication prior (ensemble) | cardiac | 561 | 0.552 [0.470, 0.644] | 0.643 (1.31x) | 0.554 (1.13x) |
| Supervised target-grouped CV: all public features + indication prior (random forest) | overall | 918 | 0.675 [0.618, 0.731] | 0.772 (1.60x) | 0.712 (1.48x) |
| Supervised target-grouped CV: all public features + indication prior (random forest) | metabolic | 359 | 0.751 [0.675, 0.822] | 0.889 (1.88x) | 0.764 (1.61x) |
| Supervised target-grouped CV: all public features + indication prior (random forest) | cardiac | 561 | 0.618 [0.542, 0.696] | 0.679 (1.38x) | 0.661 (1.35x) |

### Honest summary

- **No zero-shot score beats the Minikel `otg_max_prod` baseline significantly overall.** The best zero-shot composite, the Minikel snapshot only fusion, reaches overall AUROC 0.571 versus 0.555 (+0.016, bootstrap p = 0.457, DeLong p = 0.292). The Open Targets 26.12 genetic association reaches 0.562 (+0.007, bootstrap p = 0.782).
- **Metabolic pairs:** the Minikel snapshot only fusion reaches AUROC 0.602 versus 0.537 (+0.064, bootstrap p = 0.02, DeLong p = 0.00422). This is the only significant zero-shot gain, it is confined to one subset, and the p-values are not corrected for the number of scores and subsets compared. Its top-10% precision in metabolic pairs is lower than the baseline's (0.528 vs 0.611).
- **Cardiac pairs:** no zero-shot score beats the baseline (Minikel snapshot only fusion 0.549 vs 0.569, bootstrap p = 0.472). Genebass is significantly worse in cardiac pairs.
- **Adding more evidence does not help zero-shot.** The fusions that add STRING/Reactome network support (0.548), or all non-clinical pillars by rank average (0.548) or whitened fusion (0.549), are at or slightly below the baseline overall. With a priori directions and equal weights, uninformative or reversed pillars dilute the genetic signal.
- **Some a priori directions are wrong on this cohort.** Reactome pathway support (AUROC 0.460) and gnomAD constraint (0.484) rank successes below failures. Their directions were kept as specified a priori and not flipped after looking at the labels, as a zero-shot protocol requires.
- **Contrast with supervised target-grouped CV.** Supervised models reach AUROC 0.649 without the indication prior and 0.689 with it, versus 0.555 for the baseline. That gain comes from learning weights, directions and interactions from trial outcomes of other targets, and part of it (the indication prior) reflects indication trial history. It is therefore not evidence about zero-shot performance. Under the strictly zero-shot protocol, public non-clinical features add little to the Minikel genetic-support baseline on this cohort, which is consistent with the concern that training on trial outcomes can exploit trial-history structure that a zero-shot evaluation does not have.
- **Scope.** Results use the full public Minikel et al. 2024 metabolic + cardiac cohort (918 pairs), not insitro's unpublished filtered subset, and in-silico public features only. Zero-shot here means no clinical-trial labels; it does not guarantee that database evidence predates every trial outcome (see the temporal caveat).

Reproduce: `python src/zero_shot.py`, then `python make_zero_shot_figure.py` and `python scripts/09_write_zero_shot_md.py`.
<!-- zero-shot:end -->

## Caveats

1. **Most of the gain over the genetics-only baseline comes from the indication success-rate prior, not from target biology.** The prior alone reaches AUROC 0.662, and our model is not significantly better than the prior alone overall (+0.027 AUROC, bootstrap p = 0.24, DeLong p = 0.13). The extra features help significantly within metabolic pairs (+0.086 AUROC, p = 0.004) and improve the Brier score (p = 0.009).
2. **Without the indication prior, the public features still beat the genetics-only baseline overall, but only through metabolic pairs.** The ensemble without the prior reaches AUROC 0.650 versus 0.555 (p = 0.001); in cardiac pairs it does not beat genetics (-0.004).
3. **The cardiac result is weaker.** Our model versus the best genetics-only score in cardiac pairs is +0.058 AUROC, bootstrap p = 0.089 (DeLong p = 0.035).
4. **The indication prior only applies when the indication already has trial history.** For entirely new indications it cannot be estimated, and the prior-only model falls to AUROC 0.458 under indication-grouped CV.
5. **Possible temporal leakage in newer features.** Network and Open Targets 26.12 features come from current database releases, whereas the trial outcomes are historical, so some feature values may post-date the outcomes. The Minikel genetics features come from the paper's snapshot.
6. **Cohort and model-selection limits.** insitro's unpublished filtered subset (301 metabolic + 339 cardiac pairs) could not be reconstructed verbatim, so results are on the full public cohort. The random forest was the best of the candidates explored on this same benchmark, so its headline AUROC may be slightly optimistic; the HGB (0.676) and ensemble (0.684) variants with identical features give the same conclusion.

## Repository layout

```
.
|-- README.md
|-- RESULTS.md                  # full results report
|-- LICENSE                     # MIT
|-- requirements.txt
|-- make_figures.py             # ROC / PR / calibration and ablation / leakage figures
|-- make_flowchart.py           # architecture flowchart with rendered-bounds margin checks
|-- data/
|   |-- README.md
|   `-- processed/features_all.tsv
|-- figures/
|   |-- architecture_flowchart.png
|   |-- roc_pr_calibration.png
|   `-- ablation_and_leakage.png
|-- results/
|   |-- results.json
|   `-- oof_predictions.tsv
|-- scripts/
|   |-- 01_build_cohort.py ... 04b_network_features.py   # feature construction from public sources
|   |-- fastcv.py               # leakage-free cross-validation engine
|   |-- common.py               # metrics, DeLong test
|   |-- 06_final_benchmark.py   # runs one model under one CV scheme
|   |-- 07_report.py            # merges out-of-fold predictions into results.json
|   `-- 08_write_results_md.py  # writes RESULTS.md
`-- tests/
```

## Reproducing

```bash
pip install -r requirements.txt

# run every model under strict target-grouped CV (each run takes well under a minute)
for m in base_score_minikel base_score_l2gprod base_lr_OTG base_hgb_OTG base_rf_OTG \
         abl_hgb_indTE_only abl_hgb_ALL_noTE ours_ens_ALL_noTE abl_rf_ALL_indTE; do
  python scripts/06_final_benchmark.py $m target
done

# leakage diagnostics
for s in random indication; do
  python scripts/06_final_benchmark.py base_rf_OTG $s
  python scripts/06_final_benchmark.py ours_hgb_ALL_indTE $s
done

python scripts/07_report.py        # writes results/results.json and results/oof_predictions.tsv
python scripts/08_write_results_md.py
python make_figures.py
python make_flowchart.py

# strictly zero-shot evaluation track
python src/zero_shot.py
python make_zero_shot_figure.py
python scripts/09_write_zero_shot_md.py

pytest -q
```

`scripts/06_final_benchmark.py NAME SCHEME` accepts the model names listed in its `SPECS` dictionary and the schemes `target`, `random` and `indication`. Set `NSEEDS` to change the number of CV repeats.

## License

Code is released under the MIT License (see `LICENSE`). The underlying Minikel et al. 2024 data release is distributed under CC BY 4.0.
