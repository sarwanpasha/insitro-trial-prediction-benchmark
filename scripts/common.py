"""Shared evaluation utilities: metrics, calibration, bootstrap CIs, DeLong test, grouped CV helpers."""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, log_loss
from scipy import stats

def ece(y, p, n_bins=10):
    """Expected calibration error with equal-width bins."""
    y = np.asarray(y, float); p = np.asarray(p, float)
    edges = np.linspace(0, 1, n_bins + 1)
    idx = np.clip(np.digitize(p, edges[1:-1]), 0, n_bins - 1)
    e = 0.0
    for b in range(n_bins):
        m = idx == b
        if m.any():
            e += m.mean() * abs(y[m].mean() - p[m].mean())
    return e

def top_decile(y, s, frac=0.10):
    """Precision among the top `frac` by score (ties broken by stable sort) and lift over base rate.
    Also returns the false-positive rate in the top decile (= 1 - precision)."""
    y = np.asarray(y); s = np.asarray(s, float)
    k = max(1, int(round(frac * len(y))))
    order = np.argsort(-s, kind='mergesort')[:k]
    prec = y[order].mean()
    return prec, prec / y.mean(), 1 - prec, k

def recall_at_fpr(y, s, target_fpr_count):
    """Recall (fraction of positives recovered) when the threshold admits `target_fpr_count` negatives."""
    y = np.asarray(y); s = np.asarray(s, float)
    order = np.argsort(-s, kind='mergesort')
    ys = y[order]
    neg = np.cumsum(ys == 0)
    k = np.searchsorted(neg, target_fpr_count, side='right')
    return ys[:k].sum() / max(1, (y == 1).sum()), k

def metrics(y, p, score=None):
    """p: probability (for Brier/ECE/log-loss); score: ranking score (defaults to p)."""
    y = np.asarray(y); p = np.clip(np.asarray(p, float), 1e-6, 1 - 1e-6)
    s = p if score is None else np.asarray(score, float)
    prec, lift, fpr, k = top_decile(y, s)
    return dict(n=len(y), positives=int(y.sum()), base_rate=float(y.mean()),
                auroc=roc_auc_score(y, s), auprc=average_precision_score(y, s),
                brier=brier_score_loss(y, p), ece=ece(y, p), logloss=log_loss(y, p),
                top_decile_precision=prec, top_decile_lift=lift, top_decile_fpr=fpr, top_decile_k=k)

# ---------------- DeLong test for two correlated ROC curves
def _midrank(x):
    J = np.argsort(x); Z = x[J]; N = len(x); T = np.zeros(N)
    i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    T2 = np.empty(N); T2[J] = T
    return T2

def delong_test(y, s1, s2):
    """Two-sided p-value for H0: AUROC(s1) == AUROC(s2), paired DeLong. Returns (auc1, auc2, p)."""
    y = np.asarray(y).astype(bool)
    preds = np.vstack([np.asarray(s1, float), np.asarray(s2, float)])
    pos = preds[:, y]; neg = preds[:, ~y]
    m, n, k = pos.shape[1], neg.shape[1], 2
    tx = np.vstack([_midrank(pos[r]) for r in range(k)])
    ty = np.vstack([_midrank(neg[r]) for r in range(k)])
    tz = np.vstack([_midrank(np.concatenate([pos[r], neg[r]])) for r in range(k)])
    aucs = (tz[:, :m].sum(axis=1) - m * (m + 1) / 2) / (m * n)
    v01 = (tz[:, :m] - tx) / n
    v10 = 1 - (tz[:, m:] - ty) / m
    sx = np.cov(v01); sy = np.cov(v10)
    S = sx / m + sy / n
    L = np.array([1, -1])
    var = L @ S @ L
    if var <= 0:
        return aucs[0], aucs[1], 1.0
    z = (aucs[0] - aucs[1]) / np.sqrt(var)
    return aucs[0], aucs[1], 2 * stats.norm.sf(abs(z))

def cluster_bootstrap(y, groups, fn, n_boot=2000, seed=0):
    """Bootstrap by resampling groups (targets) with replacement. fn(idx) -> dict of stats.
    Returns dict stat -> (point, lo, hi, boot_values)."""
    rng = np.random.default_rng(seed)
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in uniq}
    point = fn(np.arange(len(y)))
    boots = {k: [] for k in point}
    for _ in range(n_boot):
        samp = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([gidx[g] for g in samp])
        yy = np.asarray(y)[idx]
        if yy.min() == yy.max():
            continue
        r = fn(idx)
        for k in r: boots[k].append(r[k])
    out = {}
    for k in point:
        b = np.array(boots[k])
        out[k] = (point[k], float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)), b)
    return out
