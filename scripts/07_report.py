"""Assemble results/results.json, results/RESULTS.md, results/oof_predictions.tsv and figures from results/oof/*.npz."""
import sys, glob, os, json
sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd

from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve, precision_recall_curve
from scipy.stats import rankdata
_RC={}
def roc_auc_score(yy, s):
    yy = np.asarray(yy); r = rankdata(s); n1 = yy.sum(); n0 = len(yy) - n1
    return float((r[yy == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
def average_precision_score(yy, s):
    yy = np.asarray(yy); o = np.argsort(-np.asarray(s), kind='mergesort'); ys = yy[o]; ss = np.asarray(s)[o]
    # handle ties: group by score
    distinct = np.r_[np.where(np.diff(ss))[0], len(ss) - 1]
    tp = np.cumsum(ys)[distinct]; cnt = distinct + 1
    prec = tp / cnt; rec = tp / ys.sum()
    return float(np.sum(np.diff(np.r_[0, rec]) * prec))

from common import ece, delong_test

F = pd.read_csv('data/processed/features_all.tsv', sep='\t')
y = F.y.values.astype(int)
P = {}
for f in glob.glob('results/oof/*.npz'):
    scheme, name = os.path.basename(f)[:-4].split('__')
    P[(scheme, name)] = dict(np.load(f))

def topk(yy, s, frac):
    k = max(1, int(round(frac * len(yy))))
    order = np.argsort(-s, kind='mergesort')[:k]
    return float(yy[order].mean()), float(yy[order].mean() / yy.mean()), k

def metrics(acc, m):
    yy = y[m]; s = acc['none'][m]
    p10, l10, k10 = topk(yy, s, .10); p20, l20, k20 = topk(yy, s, .20)
    d = dict(n=int(m.sum()), positives=int(yy.sum()), base_rate=float(yy.mean()), auroc=float(roc_auc_score(yy, s)),
             auprc=float(average_precision_score(yy, s)), top10_precision=p10, top10_lift=l10, top20_precision=p20, top20_lift=l20)
    for cal in ['none', 'platt', 'isotonic']:
        d[f'brier_{cal}'] = float(brier_score_loss(yy, np.clip(acc[cal][m], 1e-6, 1 - 1e-6)))
        d[f'ece_{cal}'] = float(ece(yy, acc[cal][m]))
    return d

SUB = {'all': np.ones(len(y), bool), 'metabolic': F.is_metabolic.values.astype(bool), 'cardiac': F.is_cardiac.values.astype(bool)}
g = F.gene.values; uniq = np.unique(g); gidx = {k: np.where(g == k)[0] for k in uniq}
rng = np.random.default_rng(0)
BOOT = []
for _ in range(2000):
    idx = np.concatenate([gidx[k] for k in rng.choice(uniq, len(uniq))])
    if y[idx].min() != y[idx].max(): BOOT.append(idx)

def stat(metric, yy, acc, idx):
    if metric == 'auroc': return roc_auc_score(yy, acc['none'][idx])
    if metric == 'auprc': return average_precision_score(yy, acc['none'][idx])
    if metric == 'brier': return brier_score_loss(yy, np.clip(acc['platt'][idx], 1e-6, 1 - 1e-6))
    if metric == 'ece': return ece(yy, acc['platt'][idx])
    if metric == 'top10_precision': return topk(yy, acc['none'][idx], .10)[0]
    if metric == 'top20_precision': return topk(yy, acc['none'][idx], .20)[0]

def paired(a, b, m, metric):
    sgn = -1 if metric in ('brier', 'ece') else 1
    base_idx = np.where(m)[0]
    point = sgn * (stat(metric, y[base_idx], a, base_idx) - stat(metric, y[base_idx], b, base_idx))
    diffs = []
    for idx in BOOT:
        ii = idx[m[idx]]
        if len(ii) < 10 or y[ii].min() == y[ii].max(): continue
        diffs.append(sgn * (stat(metric, y[ii], a, ii) - stat(metric, y[ii], b, ii)))
    diffs = np.array(diffs)
    p = 2 * min((diffs <= 0).mean(), (diffs >= 0).mean())
    return dict(diff=float(point), ci_lo=float(np.percentile(diffs, 2.5)), ci_hi=float(np.percentile(diffs, 97.5)),
                p_boot=float(max(p, 1 / len(diffs))), n_boot=int(len(diffs)), note='positive diff = first model better')

def ci(acc, m, metric):
    vals = []
    for idx in BOOT:
        ii = idx[m[idx]]
        if y[ii].min() == y[ii].max(): continue
        vals.append(stat(metric, y[ii], acc, ii))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]

OURS = 'abl_rf_ALL_indTE'
GEN = ['base_score_minikel', 'base_score_l2gprod', 'base_lr_OTG', 'base_lgbm_OTG', 'base_hgb_OTG', 'base_rf_OTG']
BASE = max(GEN, key=lambda n: roc_auc_score(y, P[('target', n)]['none']))
res = {'dataset': dict(n_ti_pairs=int(len(F)), positives=int(y.sum()), positive_rate=float(y.mean()), n_targets=int(F.gene.nunique()),
        n_indications=int(F.indication_mesh_id.nunique()),
        metabolic=dict(n=int(SUB['metabolic'].sum()), positives=int(y[SUB['metabolic']].sum())),
        cardiac=dict(n=int(SUB['cardiac'].sum()), positives=int(y[SUB['cardiac']].sum())),
        source='Minikel et al. 2024 (Nature) public Pharmaprojects-derived target-indication table; succ_2_3 (Phase II->III) non-missing; indication area metabolic or cardiovascular',
        insitro_reported_subset=dict(metabolic=dict(n=301, positives=131), cardiac=dict(n=339, positives=146))),
    'protocol': dict(outer_cv='repeated 5-fold CV, 5 repeats (seeds 0-4); out-of-fold predictions averaged over repeats',
        schemes={'target': 'StratifiedGroupKFold grouped by gene target (primary, strict)', 'random': 'naive StratifiedKFold (leakage diagnostic)',
                 'indication': 'StratifiedGroupKFold grouped by indication MeSH id (same target may appear in train and test)'},
        inner_cv='5-fold CV with the same grouping inside each outer training fold: inner-OOF indication target encoding for training rows, and inner-OOF predictions for Platt/isotonic calibrators',
        leakage_controls='target encoding, median imputation, model and calibrators fitted on outer-training folds only',
        significance='paired DeLong test on OOF scores (AUROC); 2,000-replicate paired bootstrap resampling targets (clusters) on fixed OOF predictions; no refitting inside the bootstrap',
        probability_metrics='Brier and ECE computed on Platt-calibrated probabilities (primary) and reported for raw / isotonic as well',
        seeds=5, ours=OURS, genetics_baselines=GEN, primary_baseline=BASE,
        models={'ours': 'Random forest (300 trees, min_samples_leaf=5) on Minikel genetics (OTG + OMIM/Genebass/PICCOLO) + gnomAD/Open Targets gene-level constraint & tractability + Open Targets 26.12 association + STRING/Reactome network features + smoothed indication target encoding',
                'ensemble': 'mean of HGB + LightGBM + L2 logistic regression probabilities on the same features'})}
res['models'] = {}
for (scheme, name), acc in sorted(P.items()):
    res['models'].setdefault(scheme, {})[name] = {sub: metrics(acc, m) for sub, m in SUB.items()}
for name in res['models']['target']:
    for sub, m in SUB.items():
        res['models']['target'][name][sub]['auroc_ci95'] = ci(P[('target', name)], m, 'auroc')
        res['models']['target'][name][sub]['auprc_ci95'] = ci(P[('target', name)], m, 'auprc')

res['comparisons'] = {}
def comp(a, b, scheme='target'):
    out = {}
    for sub, m in SUB.items():
        idx = np.where(m)[0]
        out[sub] = {'delong_p_auroc': float(delong_test(y[idx], P[(scheme, a)]['none'][idx], P[(scheme, b)]['none'][idx])[2])}
        for met in ['auroc', 'auprc', 'brier', 'ece', 'top10_precision', 'top20_precision']:
            out[sub][met] = paired(P[(scheme, a)], P[(scheme, b)], m, met)
    return out
target_names = list(res['models']['target'])
for n in target_names:
    if n not in (OURS, 'prior'):
        res['comparisons'][f'{OURS} vs {n}'] = comp(OURS, n)
for n in ['ours_ens_ALL_indTE', 'ours_ens_ALL_noTE', 'abl_hgb_ALL_noTE', 'abl_hgb_NET', 'abl_hgb_indTE_only', 'abl_hgb_OTG_indTE']:
    res['comparisons'][f'{n} vs {BASE}'] = comp(n, BASE)
res['comparisons'][f'{OURS} vs abl_hgb_indTE_only'] = comp(OURS, 'abl_hgb_indTE_only')

res['leakage_diagnostic'] = {}
for scheme in ['random', 'indication']:
    for n in res['models'].get(scheme, {}):
        if ('target', n) in P:
            res['leakage_diagnostic'][f'{scheme}:{n}'] = dict(
                auroc_grouped=float(roc_auc_score(y, P[(scheme, n)]['none'])), auroc_target_grouped=float(roc_auc_score(y, P[('target', n)]['none'])),
                delta=float(roc_auc_score(y, P[(scheme, n)]['none']) - roc_auc_score(y, P[('target', n)]['none'])))
json.dump(res, open('results/results.json', 'w'), indent=2)

preds = F[['ti_uid', 'gene', 'indication_mesh_id', 'indication_mesh_term', 'area', 'is_metabolic', 'is_cardiac', 'y']].copy()
for (scheme, name), acc in sorted(P.items()):
    for k in ['none', 'platt', 'isotonic']:
        preds[f'{scheme}|{name}|{k}'] = acc[k]
preds.to_csv('results/oof_predictions.tsv', sep='\t', index=False)

# ---------------- figures
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16, 'legend.fontsize': 12, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
                     'axes.spines.top': False, 'axes.spines.right': False})
os.makedirs('results/figures', exist_ok=True)
show = [(BASE, 'Genetics-only baseline', '#7f7f7f'), ('abl_hgb_indTE_only', 'Indication prior only', '#e1a325'),
        ('ours_ens_ALL_noTE', 'All public features, no indication prior', '#4c9f70'), (OURS, 'Ours: all public features + indication prior', '#1f4e9c')]
fig, ax = plt.subplots(1, 3, figsize=(24, 7.2))
for n, lab, c in show:
    s = P[('target', n)]['none']
    fpr, tpr, _ = roc_curve(y, s); ax[0].plot(fpr, tpr, lw=3, color=c, label=f'{lab} (AUROC {roc_auc_score(y, s):.3f})')
    pr, rc, _ = precision_recall_curve(y, s); ax[1].plot(rc, pr, lw=3, color=c, label=f'{lab} (AUPRC {average_precision_score(y, s):.3f})')
ax[0].plot([0, 1], [0, 1], 'k--', lw=1.2); ax[0].set(xlabel='False positive rate', ylabel='True positive rate', title='ROC: target-grouped 5-fold CV')
ax[1].axhline(y.mean(), color='k', ls='--', lw=1.2, label=f'Prevalence {y.mean():.2f}'); ax[1].set(xlabel='Recall', ylabel='Precision', title='Precision-recall: target-grouped 5-fold CV')
ax[0].legend(loc='lower right'); ax[1].legend(loc='lower left')
for n, lab, c in [show[0], show[3]]:
    p = P[('target', n)]['platt']
    bins = np.linspace(0, 1, 9); xs, ys = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        mm = (p >= lo) & (p < hi if hi < 1 else p <= hi)
        if mm.sum() >= 5: xs.append(p[mm].mean()); ys.append(y[mm].mean())
    ax[2].plot(xs, ys, 'o-', lw=3, ms=9, color=c, label=f'{lab} (Brier {brier_score_loss(y, p):.3f}, ECE {ece(y, p):.3f})')
ax[2].plot([0, 1], [0, 1], 'k--', lw=1.2); ax[2].set(xlabel='Predicted probability (Platt-calibrated)', ylabel='Observed success rate', title='Calibration (reliability)')
ax[2].legend(loc='upper left')
fig.tight_layout(); fig.savefig('results/figures/roc_pr_calibration.png', dpi=300); plt.close(fig)

order = [('base_score_minikel', 'Minikel genetic-support score'), (BASE, 'Best genetics-only model'), ('abl_hgb_OTG+OTHER', '+ OMIM/Genebass/PICCOLO'),
         ('abl_hgb_OTG+OTHER+GENE', '+ gnomAD constraint / tractability'), ('abl_hgb_OTG+OTHER+GENE+OT26', '+ Open Targets 26.12'),
         ('abl_hgb_NET', 'STRING/Reactome network only'), ('abl_hgb_ALL_noTE', 'All public features, no indication prior'),
         ('abl_hgb_indTE_only', 'Indication prior only'), (OURS, 'Ours: all public features + indication prior')]
order = [(n, l) for n, l in order if ('target', n) in P]
fig, ax = plt.subplots(1, 2, figsize=(22, 8))
ypos = np.arange(len(order))[::-1]
vals = [roc_auc_score(y, P[('target', n)]['none']) for n, _ in order]
cols = ['#1f4e9c' if n == OURS else '#7f7f7f' for n, _ in order]
los = [ci(P[('target', n)], SUB['all'], 'auroc') for n, _ in order]
ax[0].barh(ypos, vals, color=cols)
ax[0].errorbar(vals, ypos, xerr=[[v - c[0] for v, c in zip(vals, los)], [c[1] - v for v, c in zip(vals, los)]], fmt='none', ecolor='k', capsize=4)
for yp, v, c in zip(ypos, vals, los): ax[0].text(c[1] + 0.008, yp, f'{v:.3f}', va='center', fontsize=13)
ax[0].axvline(0.5, color='k', ls='--', lw=1.2); ax[0].set_yticks(ypos); ax[0].set_yticklabels([l for _, l in order])
ax[0].set(xlabel='AUROC (target-grouped CV, 95% cluster-bootstrap CI)', xlim=(0.4, 0.82), title='Ablation: target-grouped AUROC')
names_l = [('base_rf_OTG', 'Genetics-only RF'), ('abl_hgb_indTE_only', 'Indication prior only'), (OURS, 'Ours (RF)'), ('ours_hgb_ALL_indTE', 'Ours (HGB)')]
names_l = [(n, l) for n, l in names_l if ('random', n) in P and ('indication', n) in P]
x = np.arange(len(names_l)); w = 0.26
for j, (scheme, lab, c) in enumerate([('random', 'Naive random 5-fold', '#d95f02'), ('indication', 'Indication-grouped', '#7570b3'), ('target', 'Target-grouped (strict)', '#1b9e77')]):
    v = [roc_auc_score(y, P[(scheme, n)]['none']) for n, _ in names_l]
    ax[1].bar(x + (j - 1) * w, v, w, color=c, label=lab)
    for xx, vv in zip(x + (j - 1) * w, v): ax[1].text(xx, vv + 0.006, f'{vv:.3f}', ha='center', fontsize=12)
ax[1].axhline(0.5, color='k', ls='--', lw=1.2); ax[1].set_xticks(x); ax[1].set_xticklabels([l for _, l in names_l])
ax[1].set(ylabel='AUROC', ylim=(0.4, 0.88), title='Leakage diagnostic: CV scheme'); ax[1].legend(loc='upper left')
fig.tight_layout(); fig.savefig('results/figures/ablation_and_leakage.png', dpi=300); plt.close(fig)
print('BASE', BASE, 'OURS', OURS)
