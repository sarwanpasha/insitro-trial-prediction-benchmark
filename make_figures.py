"""Regenerate the result figures (300 DPI, large fonts) from results/oof_predictions.tsv and results/results.json."""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve, precision_recall_curve

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, 'results'); FIG = os.path.join(ROOT, 'figures')
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 19, 'axes.titlesize': 23, 'axes.labelsize': 21,
                     'xtick.labelsize': 18, 'ytick.labelsize': 18, 'legend.fontsize': 16.5, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 1.3})

def ece(y, p, n_bins=10):
    edges = np.linspace(0, 1, n_bins + 1); idx = np.clip(np.digitize(p, edges[1:-1]), 0, n_bins - 1); e = 0.0
    for b in range(n_bins):
        m = idx == b
        if m.any(): e += m.mean() * abs(y[m].mean() - p[m].mean())
    return e

P = pd.read_csv(os.path.join(RES, 'oof_predictions.tsv'), sep='\t')
R = json.load(open(os.path.join(RES, 'results.json')))
y = P.y.values.astype(int)
BASE = R['protocol']['primary_baseline']; OURS = R['protocol']['ours']
col = lambda scheme, name, cal='none': P[f'{scheme}|{name}|{cal}'].values

# ---------------- Figure: ROC, PR, calibration
show = [(BASE, 'Genetics-only baseline', '#7f7f7f'), ('abl_hgb_indTE_only', 'Indication prior only', '#e1a325'),
        ('ours_ens_ALL_noTE', 'All public features, no indication prior', '#4c9f70'), (OURS, 'Ours: all public features + indication prior', '#1f4e9c')]
fig, ax = plt.subplots(1, 3, figsize=(27, 10.2))
for n, lab, c in show:
    s = col('target', n)
    fpr, tpr, _ = roc_curve(y, s); ax[0].plot(fpr, tpr, lw=3.4, color=c, label=f'{lab} (AUROC {roc_auc_score(y, s):.3f})')
    pr, rc, _ = precision_recall_curve(y, s); ax[1].plot(rc, pr, lw=3.4, color=c, label=f'{lab} (AUPRC {average_precision_score(y, s):.3f})')
ax[0].plot([0, 1], [0, 1], 'k--', lw=1.4)
ax[0].set(xlabel='False positive rate', ylabel='True positive rate', title='ROC: target-grouped 5-fold CV', xlim=(-0.02, 1.02), ylim=(-0.02, 1.02))
ax[1].axhline(y.mean(), color='k', ls='--', lw=1.4, label=f'Prevalence {y.mean():.2f}')
ax[1].set(xlabel='Recall', ylabel='Precision', title='Precision-recall: target-grouped 5-fold CV', xlim=(-0.02, 1.02), ylim=(0.0, 1.02))
ax[0].legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), framealpha=0.95, ncol=1)
ax[1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), framealpha=0.95, ncol=1)
for n, lab, c in [show[0], show[3]]:
    p = col('target', n, 'platt')
    bins = np.linspace(0, 1, 9); xs, ys = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        mm = (p >= lo) & ((p < hi) if hi < 1 else (p <= hi))
        if mm.sum() >= 5: xs.append(p[mm].mean()); ys.append(y[mm].mean())
    o = np.argsort(xs)
    xs, ys = np.array(xs)[o], np.array(ys)[o]
    ax[2].plot(xs, ys, 'o-', lw=3.4, ms=12, color=c, label=f'{lab}\n(Brier {brier_score_loss(y, p):.3f}, ECE {ece(y, p):.3f})')
ax[2].plot([0, 1], [0, 1], 'k--', lw=1.4)
ax[2].set(xlabel='Predicted probability (Platt-calibrated)', ylabel='Observed success rate', title='Calibration (reliability)', xlim=(0, 1), ylim=(0, 1))
ax[2].legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), framealpha=0.95, ncol=1)
fig.tight_layout(w_pad=3.0)
fig.savefig(os.path.join(FIG, 'roc_pr_calibration.png'), dpi=300); plt.close(fig)

# ---------------- Figure: ablation + leakage
T = R['models']['target']
order = [('base_score_minikel', 'Minikel genetic-support score'), (BASE, 'Best genetics-only model'), ('abl_hgb_OTG+OTHER', '+ OMIM/Genebass/PICCOLO'),
         ('abl_hgb_OTG+OTHER+GENE', '+ gnomAD constraint / tractability'), ('abl_hgb_OTG+OTHER+GENE+OT26', '+ Open Targets 26.12'),
         ('abl_hgb_NET', 'STRING/Reactome network only'), ('abl_hgb_ALL_noTE', 'All public features, no indication prior'),
         ('abl_hgb_indTE_only', 'Indication prior only'), (OURS, 'Ours: all public features + indication prior')]
fig, ax = plt.subplots(1, 2, figsize=(27, 10), gridspec_kw={'width_ratios': [1.25, 1]})
ypos = np.arange(len(order))[::-1]
vals = [T[n]['all']['auroc'] for n, _ in order]; cis = [T[n]['all']['auroc_ci95'] for n, _ in order]
cols = ['#1f4e9c' if n == OURS else '#8a8a8a' for n, _ in order]
ax[0].barh(ypos, vals, color=cols, height=0.72)
ax[0].errorbar(vals, ypos, xerr=[[v - c[0] for v, c in zip(vals, cis)], [c[1] - v for v, c in zip(vals, cis)]], fmt='none', ecolor='k', capsize=6, lw=1.8)
for yp, v, c in zip(ypos, vals, cis): ax[0].text(c[1] + 0.008, yp, f'{v:.3f}', va='center', fontsize=18)
ax[0].axvline(0.5, color='k', ls='--', lw=1.4)
ax[0].set_yticks(ypos); ax[0].set_yticklabels([l for _, l in order], fontsize=19)
ax[0].set(xlabel='AUROC (target-grouped CV, 95% cluster-bootstrap CI)', xlim=(0.4, 0.84), title='Ablation: target-grouped AUROC')

names_l = [('base_rf_OTG', 'Genetics-only\nrandom forest'), ('abl_hgb_indTE_only', 'Indication\nprior only'), ('ours_hgb_ALL_indTE', 'All features +\nindication prior (HGB)')]
x = np.arange(len(names_l)); w = 0.26
for j, (scheme, lab, c) in enumerate([('random', 'Naive random 5-fold', '#d95f02'), ('indication', 'Indication-grouped', '#7570b3'), ('target', 'Target-grouped (strict)', '#1b9e77')]):
    v = [R['models'][scheme][n]['all']['auroc'] for n, _ in names_l]
    ax[1].bar(x + (j - 1) * w, v, w, color=c, label=lab)
    for xx, vv in zip(x + (j - 1) * w, v): ax[1].text(xx, vv + 0.012, f'{vv:.3f}', ha='center', va='bottom', fontsize=17)
ax[1].axhline(0.5, color='k', ls='--', lw=1.4)
ax[1].set_xticks(x); ax[1].set_xticklabels([l for _, l in names_l], fontsize=19)
ax[1].set(ylabel='AUROC', ylim=(0.4, 0.93), title='Leakage diagnostic: cross-validation scheme')
ax[1].legend(loc='upper left', framealpha=0.95, ncol=1)
fig.tight_layout(w_pad=3.0)
fig.savefig(os.path.join(FIG, 'ablation_and_leakage.png'), dpi=300); plt.close(fig)
print('figures written to', FIG)
