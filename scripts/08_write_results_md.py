import json
R = json.load(open('results/results.json'))
T = R['models']['target']; BASE = R['protocol']['primary_baseline']; OURS = 'abl_rf_ALL_indTE'
LBL = {
 'prior': 'Prevalence prior', 'base_score_minikel': 'Minikel genetic-support score (otg_maxsim_l2g05)',
 'base_score_l2gprod': 'Minikel L2G x similarity score (otg_max_prod)', 'base_lr_OTG': 'Genetics-only: L2 logistic regression (Minikel OTG features)',
 'base_lgbm_OTG': 'Genetics-only: LightGBM (Minikel OTG features)', 'base_hgb_OTG': 'Genetics-only: HistGradientBoosting (Minikel OTG features)',
 'base_rf_OTG': 'Genetics-only: Random forest (Minikel OTG features)',
 'abl_hgb_OTG+OTHER': 'Ablation: + OMIM / Genebass / PICCOLO genetics (HGB)', 'abl_hgb_OTG+OTHER+GENE': 'Ablation: + gnomAD constraint / tractability (HGB)',
 'abl_hgb_OTG+OTHER+GENE+OT26': 'Ablation: + Open Targets 26.12 associations (HGB)', 'abl_hgb_NET': 'Ablation: STRING/Reactome network features only (HGB)',
 'abl_hgb_ALL_noTE': 'Ablation: all public features, no indication prior (HGB)', 'ours_ens_ALL_noTE': 'Ablation: all public features, no indication prior (HGB+LGBM+LR ensemble)',
 'abl_hgb_indTE_only': 'Ablation: indication success-rate prior only (target-encoded indication + area)',
 'abl_hgb_OTG_indTE': 'Ablation: genetics (OTG) + indication prior (HGB)', 'abl_lr_ALL_indTE': 'All public features + indication prior (logistic regression)',
 'ours_hgb_ALL_indTE': 'All public features + indication prior (HGB)', 'ours_ens_ALL_indTE': 'Ensemble (HGB+LGBM+LR): all public features + indication prior',
 OURS: '**Ours: random forest on all public features + indication prior**'}
order = ['prior','base_score_minikel','base_score_l2gprod','base_lr_OTG','base_lgbm_OTG','base_hgb_OTG','base_rf_OTG','abl_hgb_OTG+OTHER','abl_hgb_OTG+OTHER+GENE',
 'abl_hgb_OTG+OTHER+GENE+OT26','abl_hgb_NET','abl_hgb_ALL_noTE','ours_ens_ALL_noTE','abl_hgb_indTE_only','abl_hgb_OTG_indTE','abl_lr_ALL_indTE','ours_hgb_ALL_indTE','ours_ens_ALL_indTE',OURS]
def row(n):
    d = T[n]['all']
    return (f"| {LBL.get(n,n)} | {d['auroc']:.4f} [{d['auroc_ci95'][0]:.3f}, {d['auroc_ci95'][1]:.3f}] | {d['auprc']:.4f} [{d['auprc_ci95'][0]:.3f}, {d['auprc_ci95'][1]:.3f}] | "
            f"{d['brier_platt']:.4f} | {d['ece_platt']:.4f} | {d['top10_precision']:.3f} ({d['top10_lift']:.2f}x) | {d['top20_precision']:.3f} ({d['top20_lift']:.2f}x) | "
            f"{T[n]['metabolic']['auroc']:.3f} | {T[n]['cardiac']['auroc']:.3f} |")
def cmp_row(key, label):
    c = R['comparisons'][key]['all']
    s = f"| {label} | {c['delong_p_auroc']:.2g} |"
    for m in ['auroc','auprc','brier','top10_precision','top20_precision']:
        b = c[m]; s += f" {b['diff']:+.4f} [{b['ci_lo']:+.3f}, {b['ci_hi']:+.3f}], p={b['p_boot']:.3g} |"
    return s
D = R['dataset']
L = []
L.append('# insitro benchmark: predicting Phase II -> III clinical trial success\n')
L.append('## Data\n')
L.append(f"- Cohort: **{D['n_ti_pairs']} target-indication (T-I) pairs**, {D['positives']} successes (prevalence {D['positive_rate']:.3f}), {D['n_targets']} targets, {D['n_indications']} indications. "
         f"Metabolic: {D['metabolic']['n']} pairs ({D['metabolic']['positives']} successes); cardiovascular: {D['cardiac']['n']} pairs ({D['cardiac']['positives']} successes); 2 pairs are in both areas.")
L.append(f"- Source: {D['source']}.")
L.append(f"- **Caveat:** insitro's post reports metabolic n={D['insitro_reported_subset']['metabolic']['n']} ({D['insitro_reported_subset']['metabolic']['positives']} successes) and cardiac n={D['insitro_reported_subset']['cardiac']['n']} ({D['insitro_reported_subset']['cardiac']['positives']} successes). That filtered subset is unpublished and cannot be reconstructed exactly, so this benchmark uses the full public Minikel et al. 2024 metabolic/cardiovascular Phase II->III cohort.\n")
L.append('## Protocol\n')
P = R['protocol']
L.append(f"- Primary evaluation: **strict target-grouped (gene) 5-fold CV**, repeated with 5 seeds (0-4); out-of-fold (OOF) predictions averaged over repeats. A target never appears in both train and test.")
L.append(f"- Leakage diagnostics: naive random stratified 5-fold CV, and indication-grouped 5-fold CV (holds out indications but lets the same target appear in train and test).")
L.append(f"- {P['inner_cv']}. {P['leakage_controls']}.")
L.append(f"- Significance: {P['significance']}. Bootstrap p-values are floored at 1/2000 = 0.0005. Brier/ECE differences are signed so that positive = first model better.")
L.append(f"- {P['probability_metrics']}.")
L.append('- Ours = ' + P['models']['ours'] + '. The indication prior is the smoothed success rate of the same indication among OTHER targets in the training folds.\n')
L.append('## Main results: strict target-grouped CV\n')
L.append('| Model | AUROC [95% CI] | AUPRC [95% CI] | Brier (Platt) | ECE (Platt) | Top-10% precision (lift) | Top-20% precision (lift) | Metabolic AUROC | Cardiac AUROC |')
L.append('|---|---|---|---|---|---|---|---|---|')
for n in order:
    if n in T: L.append(row(n))
L.append('')
L.append(f"Primary genetics-only baseline = **{LBL[BASE]}** (highest target-grouped AUROC among the genetics-only baselines).\n")
L.append('## Paired comparisons under strict target-grouped CV (all pairs)\n')
L.append('| Comparison | DeLong p (AUROC) | dAUROC [95% CI], boot p | dAUPRC [95% CI], boot p | Brier improvement [95% CI], boot p | dTop-10% precision, boot p | dTop-20% precision, boot p |')
L.append('|---|---|---|---|---|---|---|')
for key, lab in [(f'{OURS} vs {BASE}', 'Ours vs best genetics-only score'), (f'{OURS} vs base_rf_OTG', 'Ours vs genetics-only random forest'),
                 (f'{OURS} vs base_hgb_OTG', 'Ours vs genetics-only HGB'), (f'{OURS} vs base_score_minikel', 'Ours vs Minikel genetic-support score'),
                 (f'{OURS} vs abl_hgb_indTE_only', 'Ours vs indication prior only'), (f'{OURS} vs abl_hgb_OTG_indTE', 'Ours vs genetics + indication prior'),
                 (f'{OURS} vs ours_ens_ALL_noTE', 'Ours vs all public features, no indication prior (ensemble)'),
                 (f'{OURS} vs abl_hgb_ALL_noTE', 'Ours vs all public features, no indication prior (HGB)'),
                 (f'{OURS} vs ours_ens_ALL_indTE', 'Ours vs ensemble with same features'),
                 ('ours_ens_ALL_noTE vs ' + BASE, 'All public features, no indication prior (ensemble) vs best genetics-only score'),
                 ('abl_hgb_NET vs ' + BASE, 'Network features only vs best genetics-only score'),
                 ('abl_hgb_indTE_only vs ' + BASE, 'Indication prior only vs best genetics-only score'),]:
    if key in R['comparisons']: L.append(cmp_row(key, lab))
    else: L.append(f'| {lab} | missing {key} |')
L.append('')
L.append('### Subsets (AUROC difference, target-cluster bootstrap p)\n')
for key in [f'{OURS} vs {BASE}', f'{OURS} vs base_rf_OTG', f'{OURS} vs abl_hgb_indTE_only', 'ours_ens_ALL_noTE vs ' + BASE]:
    c = R['comparisons'][key]
    L.append(f"- {key}: metabolic {c['metabolic']['auroc']['diff']:+.4f} (p={c['metabolic']['auroc']['p_boot']:.3g}); cardiac {c['cardiac']['auroc']['diff']:+.4f} (p={c['cardiac']['auroc']['p_boot']:.3g}, DeLong p={c['cardiac']['delong_p_auroc']:.3g})")
L.append('')
L.append('## Leakage diagnostic\n')
L.append('| Model | Naive random 5-fold | Indication-grouped 5-fold | Target-grouped 5-fold (strict) |')
L.append('|---|---|---|---|')
for n, lab in [('base_rf_OTG','Genetics-only random forest'),('base_hgb_OTG','Genetics-only HGB'),('abl_hgb_indTE_only','Indication prior only'),
               ('ours_hgb_ALL_indTE','All public features + indication prior (HGB)'),('ours_ens_ALL_indTE','Ensemble + indication prior'),
               ('ours_ens_ALL_noTE','All public features, no indication prior (ensemble)'),('abl_hgb_ALL_noTE','All public features, no indication prior (HGB)')]:
    vals = []
    for sch in ['random','indication','target']:
        v = R['models'].get(sch, {}).get(n)
        vals.append(f"{v['all']['auroc']:.4f}" if v else 'n/a')
    L.append(f'| {lab} | ' + ' | '.join(vals) + ' |')
L.append('')
L.append('- Random CV inflates the genetics-only random forest from 0.553 (target-grouped) to 0.709 because rows sharing a target (target-level genetic features and correlated outcomes) land in both train and test. Indication-grouped CV shows the same inflation (0.703) because it still lets the same target cross folds.')
L.append('- The indication-prior-only model drops to AUROC 0.458 under indication-grouped CV, because a held-out indication has no training rows to estimate its success rate from. Under target-grouped CV it scores 0.662, i.e. it uses the outcomes of other targets in the same indication.')
L.append('- A fully target-AND-indication-disjoint split is not usable here: the target-indication bipartite graph has one giant connected component covering 868 of 918 pairs (33 components total).\n')
L.append('## Interpretation and honest caveats\n')
L.append('1. **Ours beats the genetics-only baseline clearly and significantly** under strict target-grouped CV (see table). The gain holds for AUROC, AUPRC, Brier score and top-10%/20% precision.')
L.append('2. **Most of that gain comes from the indication success-rate prior, not from target biology.** The indication-prior-only model already reaches AUROC 0.662, and Ours minus indication-prior-only is small and not significant overall (+0.027 AUROC, bootstrap p=0.24, DeLong p=0.13). The extra features do help significantly within metabolic pairs (+0.086 AUROC, p=0.004) and improve Brier score (p=0.009).')
L.append('3. Without the indication prior, all public features combined (ensemble) still beat the genetics-only baseline overall (0.650 vs 0.555, p=0.001), driven by metabolic pairs; in cardiac pairs the no-prior feature model does not beat genetics (AUROC difference -0.004). Network features (STRING/Reactome) carry most of that signal; adding OMIM/Genebass/PICCOLO, gnomAD constraint or Open Targets 26.12 on top of the Minikel OTG genetics does not improve AUROC (0.54-0.55).')
L.append('4. In cardiac pairs, Ours vs the best genetics-only score is +0.058 AUROC with bootstrap p=0.089 (DeLong p=0.035): a weaker, borderline result.')
L.append('5. The indication prior is legitimate only for the use case "new target for an indication that already has trial history". For entirely new indications it is unavailable (see indication-grouped result).')
L.append('6. Temporal caveat: network and Open Targets 26.12 features come from current database releases, while the trial outcomes are historical, so some features may post-date the outcomes. The Minikel genetics features come from the paper\'s snapshot.')
L.append('7. Model choice: the random forest was the best of the previously explored candidates on this same benchmark, so its headline AUROC may be slightly optimistic; the HGB (0.676) and ensemble (0.684) variants with identical features give the same conclusion.')
L.append('8. insitro\'s unpublished filtered subset (301 metabolic + 339 cardiac pairs) could not be reconstructed verbatim; results are on the full public cohort.\n')
L.append('## Files\n')
L.append('- `results/results.json`: all metrics, CIs, paired tests, leakage diagnostics. `results/oof_predictions.tsv`: averaged OOF predictions. `results/oof/*.npz`: per-model OOF predictions.')
L.append('- `results/figures/roc_pr_calibration.png`, `results/figures/ablation_and_leakage.png` (300 DPI).')
L.append('- Reproduce: `python scripts/06_final_benchmark.py NAME SCHEME` for each model/scheme, then `python scripts/07_report.py` and `python scripts/08_write_results_md.py`.')
open('results/RESULTS.md','w').write('\n'.join(L) + '\n')
print('written')
