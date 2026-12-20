"""Strictly zero-shot evaluation track for Phase II -> III clinical trial success prediction.

Zero-shot here means: no clinical-trial outcome label (succ_2_3 / y) is used anywhere to build,
scale, weight, orient or calibrate a score. Every feature direction is fixed a priori from
domain biology (listed in DIRECTIONS) and every composite weight is fixed a priori or estimated
from the feature matrix X alone.

The scoring functions in this module take ONLY a feature table. Labels are read exclusively by
the evaluation code at the bottom of the file, after all scores have been computed.

Usage (from the repository root):
    python src/zero_shot.py
writes results/zero_shot_results.json, results/zero_shot_scores.tsv and
results/zero_shot_feature_audit.tsv, and figures/zero_shot_comparison.png.
"""
import inspect
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import delong_test  # noqa: E402

DATA = os.path.join(ROOT, 'data', 'processed', 'features_all.tsv')
LABEL = 'y'

# ----------------------------------------------------------------------------------------------
# Feature leakage audit: every column of data/processed/features_all.tsv is classified here.
# status: 'id'          identifier / cohort descriptor, never scored
#         'label'       the outcome itself
#         'excluded'    excluded from the zero-shot track (reason given)
#         'allowed'     non-clinical biological feature usable zero-shot
# ----------------------------------------------------------------------------------------------
AUDIT_RULES = [
    # (matcher, status, source, reason)
    (lambda c: c in ('ti_uid', 'gene', 'indication_mesh_id', 'indication_mesh_term', 'ensg'), 'id',
     'Minikel et al. 2024 release', 'Identifier.'),
    (lambda c: c in ('area', 'is_metabolic', 'is_cardiac'), 'id',
     'Minikel et al. 2024 release (indication areas)', 'Cohort descriptor; used only to define the Metabolic and Cardiac evaluation subsets.'),
    (lambda c: c == 'genetic_insight', 'id',
     'Minikel et al. 2024 release (indication table)', 'Indication-level descriptor of which genetic evidence types exist; not scored.'),
    (lambda c: c == 'y', 'label', 'Minikel et al. 2024 release (succ_2_3)', 'Outcome (Phase II -> III success). Used only to compute metrics.'),
    (lambda c: c == 'ccat', 'excluded',
     'Minikel et al. 2024 release (combined clinical development phase)',
     'Clinical-trial development status of the target-indication pair (Phase II / Phase III / Launched). It is a direct function of the outcome: '
     'Phase II = failure, Phase III or Launched = success. Direct label leakage.'),
    (lambda c: c == 'orphan', 'excluded',
     'Minikel et al. 2024 release (indication orphan flag)',
     'Indication-level flag kept out as a conservative choice: it is not biological evidence for the target, and orphan indications differ in trial and regulatory history.'),
    (lambda c: c == 'ot_target_class', 'excluded',
     'Open Targets 26.12 target annotation', 'Categorical target-class annotation; the numeric tractability / target-class gene lists (gl_*) are used instead.'),
    (lambda c: c == 'ot26_mapped', 'excluded', 'Open Targets 26.12 disease mapping',
     'Indicator that the indication MeSH term maps to an Open Targets disease; a mapping artifact, not evidence.'),
    (lambda c: c == 'has_otg', 'excluded', 'Minikel et al. 2024 release', 'Indicator of any OTG association row; redundant with the OTG genetic-support scores.'),
    (lambda c: c == 'omim_any_lof', 'excluded', 'Minikel et al. 2024 release (OMIM)', 'Constant (all zeros) in this cohort.'),
    (lambda c: c in ('otg_best_year', 'otg_best_absbeta', 'otg_best_maf', 'otg_max_absbeta_sim08', 'otg_min_maf_sim08'), 'excluded',
     'Minikel et al. 2024 release (OTG association properties)',
     'Association metadata (publication year, effect size, allele frequency) without an a priori monotone relationship to trial success.'),
    (lambda c: c in ('otg_ind_n_genes_supp08', 'otg_ind_n_genes_supp05', 'all_ind_n_genes_supp08', 'all_ind_n_genes_supp05'), 'excluded',
     'Minikel et al. 2024 release (indication-level gene counts)',
     'Indication-level counts (how many genes are genetically supported for the indication). Indication-level properties can proxy indication trial history, so they are excluded.'),
    (lambda c: c.startswith('net_') and '_sharedtrait_' in c, 'excluded',
     'Minikel et al. 2024 release (shared associated traits)',
     'Neighbourhood defined by shared GWAS/OMIM trait associations rather than a molecular network (STRING/Reactome); excluded to keep the network pillar molecular.'),
    (lambda c: c.startswith(('otg_', 'omim_', 'genebass_', 'piccolo_')), 'allowed',
     'Minikel et al. 2024 genetic-support snapshot (Open Targets Genetics GWAS/L2G, OMIM, Genebass, PICCOLO)',
     'Human genetic evidence linking the target to the indication; no clinical-trial or drug information.'),
    (lambda c: c in ('loeuf', 'oe_lof', 'lof_z', 'oe_mis', 'mis_z', 'oe_syn'), 'allowed',
     'Open Targets 26.12 target constraint (gnomAD)', 'Gene-level population constraint; no disease or drug information.'),
    (lambda c: c.startswith('gl_'), 'allowed', 'Minikel et al. 2024 release gene lists (tractability / target class)',
     'Gene-level tractability and target-class membership; no indication-specific drug or trial information.'),
    (lambda c: c.startswith('ot26_'), 'allowed', 'Open Targets 26.12 association by datasource, genetic datasources only',
     'Genetic datasource association score (GWAS credible sets, gene burden, EVA, Genomics England, Orphanet, Gene2Phenotype, ClinGen, UniProt variants). '
     'Clinical precedence (ChEMBL known drugs) and literature (Europe PMC) datasources were never extracted.'),
    (lambda c: c.startswith('gb_'), 'allowed', 'Open Targets 26.12 gene-burden evidence',
     'Gene-burden genetic evidence for the indication; no drug or trial information.'),
    (lambda c: c.startswith('net_'), 'allowed', 'STRING v12.0 / Reactome + Minikel et al. 2024 genetic support of network neighbours',
     'Guilt-by-association genetic support of STRING interaction partners or Reactome pathway co-members; no drug or trial information.'),
]

FORBIDDEN_TOKENS = ('chembl', 'known_drug', 'clinical_precedence', 'drug', 'trial', 'phase', 'ccat', 'succ', 'launch', 'approved')


def audit_columns(columns):
    rows = []
    for c in columns:
        for match, status, source, reason in AUDIT_RULES:
            if match(c):
                rows.append(dict(column=c, status=status, source=source, reason=reason))
                break
        else:
            raise ValueError(f'column {c!r} is not covered by the leakage audit')
    return pd.DataFrame(rows)


def allowed_columns(columns):
    a = audit_columns(columns)
    return a.loc[a.status == 'allowed', 'column'].tolist()


# ----------------------------------------------------------------------------------------------
# A priori feature directions (+1: larger value = more evidence = higher predicted success).
# Fixed from domain biology before any label is examined:
#  * stronger / more similar human genetic association of the target with the indication -> +
#  * stronger constraint (lower LOEUF, lower observed/expected LoF) -> + (constrained genes are
#    more often dosage-sensitive disease genes); constraint z-scores increase with constraint -> +
#  * tractable target / established druggable class -> +
#  * genetically supported network neighbours -> +
# ----------------------------------------------------------------------------------------------
NEGATIVE_DIRECTION = {'loeuf', 'oe_lof', 'oe_mis', 'oe_syn'}


def direction(col):
    return -1.0 if col in NEGATIVE_DIRECTION else 1.0


def oriented_rank(X, col):
    """Percentile rank in [0, 1] of an allowed feature, oriented by its a priori direction.
    Missing values are filled with the median of the observed values (label-free)."""
    if col not in ALLOWED:
        raise ValueError(f'{col!r} is not an allowed zero-shot feature')
    v = pd.to_numeric(X[col], errors='coerce').astype(float)
    v = v.fillna(v.median())
    r = rankdata(v.values, method='average') / len(v)
    return r if direction(col) > 0 else 1.0 - r + 1.0 / len(v)


def _pillar(X, cols):
    return np.mean([oriented_rank(X, c) for c in cols], axis=0)


# Pillars: independent non-clinical evidence types. Members of a pillar are averaged so that a
# pillar with many columns does not dominate the composite.
PILLARS_MINIKEL = {
    'OTG GWAS genetic support': ['otg_max_prod', 'otg_maxsim_l2g05'],
    'OMIM Mendelian': ['omim_max_sim'],
    'Genebass burden': ['genebass_max_sim'],
    'PICCOLO': ['piccolo_max_sim', 'piccolo_max_h4'],
    'Tractability / target class': ['gl_sm_tractable', 'gl_ab_tractable'],
}
PILLARS_NETWORK = {
    'STRING network support': ['net_all_string700_top5mean', 'net_all_string700_max'],
    'Reactome pathway support': ['net_all_reactome_top5mean', 'net_all_reactome_max'],
}
PILLARS_POST2024 = {
    'gnomAD constraint': ['loeuf', 'oe_lof'],
    'Open Targets 26.12 genetic associations': ['ot26_gen_anc_max', 'ot26_gen_direct_max'],
}


def pillar_matrix(X, pillars):
    return np.column_stack([_pillar(X, cols) for cols in pillars.values()])


def domain_balanced_rank_average(X, pillars):
    """Equal-weight average of pillar percentile ranks (weights fixed a priori, 1 per pillar)."""
    return pillar_matrix(X, pillars).mean(axis=1)


def whitened_rank_fusion(X, pillars, shrink=0.1):
    """Decorrelated rank fusion. Pillar ranks are standardised and whitened with the shrunk
    pillar correlation matrix estimated from X only, then averaged with equal a priori signs (+1).
    No labels are used."""
    P = pillar_matrix(X, pillars)
    Z = (P - P.mean(0)) / np.where(P.std(0) > 0, P.std(0), 1.0)
    C = np.corrcoef(Z, rowvar=False)
    C = (1 - shrink) * C + shrink * np.eye(C.shape[0])
    w, V = np.linalg.eigh(C)
    W = V @ np.diag(1.0 / np.sqrt(np.clip(w, 1e-8, None))) @ V.T
    return (Z @ W).mean(axis=1)


# ----------------------------------------------------------------------------------------------
# Scores. Each entry: name -> (function of X only, group, description)
# ----------------------------------------------------------------------------------------------
def _single(col):
    return lambda X: oriented_rank(X, col)


SCORES = {
    'Minikel genetic-support score (otg_maxsim_l2g05)': (_single('otg_maxsim_l2g05'), 'baseline', 'Minikel snapshot'),
    'Minikel L2G x similarity score (otg_max_prod)': (_single('otg_max_prod'), 'baseline', 'Minikel snapshot; reference baseline'),
    'OMIM / Mendelian similarity (omim_max_sim)': (_single('omim_max_sim'), 'baseline', 'Minikel snapshot'),
    'Genebass similarity (genebass_max_sim)': (_single('genebass_max_sim'), 'baseline', 'Minikel snapshot'),
    'PICCOLO similarity (piccolo_max_sim)': (_single('piccolo_max_sim'), 'baseline', 'Minikel snapshot'),
    'gnomAD constraint (-LOEUF)': (_single('loeuf'), 'baseline', 'Open Targets 26.12 / gnomAD'),
    'Small-molecule tractability (gl_sm_tractable)': (_single('gl_sm_tractable'), 'baseline', 'Minikel gene lists'),
    'Open Targets 26.12 genetic association (ot26_gen_anc_max)': (_single('ot26_gen_anc_max'), 'baseline', 'Open Targets 26.12, genetic datasources'),
    'STRING network support (net_all_string700_top5mean)': (_single('net_all_string700_top5mean'), 'baseline', 'STRING v12.0 + Minikel genetic support'),
    'Reactome pathway support (net_all_reactome_top5mean)': (_single('net_all_reactome_top5mean'), 'baseline', 'Reactome + Minikel genetic support'),
    'Zero-shot fusion, Minikel snapshot only (domain-balanced rank average)': (
        lambda X: domain_balanced_rank_average(X, PILLARS_MINIKEL), 'fusion_minikel', 'Minikel snapshot only'),
    'Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average)': (
        lambda X: domain_balanced_rank_average(X, {**PILLARS_MINIKEL, **PILLARS_NETWORK}), 'fusion_minikel', 'Minikel snapshot + STRING/Reactome'),
    'Zero-shot fusion, full non-clinical (domain-balanced rank average)': (
        lambda X: domain_balanced_rank_average(X, {**PILLARS_MINIKEL, **PILLARS_NETWORK, **PILLARS_POST2024}), 'fusion_full', 'All non-clinical pillars'),
    'Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion)': (
        lambda X: whitened_rank_fusion(X, {**PILLARS_MINIKEL, **PILLARS_NETWORK, **PILLARS_POST2024}), 'fusion_full', 'All non-clinical pillars'),
}
REFERENCE = 'Minikel L2G x similarity score (otg_max_prod)'


def load_features(path=DATA):
    """Load the feature table WITHOUT the outcome column and WITHOUT excluded columns."""
    F = pd.read_csv(path, sep='\t')
    global ALLOWED
    ALLOWED = set(allowed_columns(F.columns))
    ids = F[['ti_uid', 'gene', 'indication_mesh_id', 'is_metabolic', 'is_cardiac']].copy()
    X = F[[c for c in F.columns if c in ALLOWED]].copy()
    return ids, X, F


ALLOWED = set()


def compute_zero_shot_scores(X):
    """Compute every zero-shot score from the feature table X. X must not contain the label."""
    if LABEL in X.columns or 'ccat' in X.columns:
        raise ValueError('zero-shot scoring received the outcome or clinical development status column')
    return pd.DataFrame({name: fn(X) for name, (fn, _, _) in SCORES.items()}, index=X.index)


def scoring_functions():
    return {name: fn for name, (fn, _, _) in SCORES.items()}


# ----------------------------------------------------------------------------------------------
# Evaluation (labels are used only from here on, and only to compute metrics)
# ----------------------------------------------------------------------------------------------
N_BOOT = 2000


def auroc(y, s):
    y = np.asarray(y); r = rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auprc(y, s):
    """Average precision with ties grouped (identical to sklearn.metrics.average_precision_score)."""
    y = np.asarray(y); s = np.asarray(s, float)
    o = np.argsort(-s, kind='mergesort'); ys = y[o]; ss = s[o]
    distinct = np.r_[np.where(np.diff(ss))[0], len(ss) - 1]
    tp = np.cumsum(ys)[distinct]; cnt = distinct + 1
    prec = tp / cnt; rec = tp / ys.sum()
    return float(np.sum(np.diff(np.r_[0, rec]) * prec))


def top_fraction(y, s, frac, n_tie_draws=200, seed=0):
    """Precision and lift among the top `frac` of pairs. Zero-shot scores are heavily tied, so the
    boundary tie group is handled by averaging over n_tie_draws random tie breaks (label-independent
    randomisation), which avoids artefacts from the row order."""
    y = np.asarray(y); s = np.asarray(s, float)
    k = max(1, int(round(frac * len(y))))
    order = np.argsort(-s, kind='mergesort')
    ss = s[order]
    thr = ss[k - 1]
    above = order[ss > thr]
    tied = order[ss == thr]
    need = k - len(above)
    base = y[above].sum()
    if need == len(tied):
        prec = (base + y[tied].sum()) / k
    else:
        rng = np.random.default_rng(seed)
        prec = np.mean([(base + y[rng.permutation(tied)[:need]].sum()) / k for _ in range(n_tie_draws)])
    return float(prec), float(prec / y.mean()), int(k)


def metric_block(y, s):
    p10, l10, k10 = top_fraction(y, s, 0.10)
    p20, l20, k20 = top_fraction(y, s, 0.20)
    return dict(n=int(len(y)), positives=int(np.sum(y)), base_rate=float(np.mean(y)), auroc=auroc(y, s), auprc=auprc(y, s),
                top10_precision=p10, top10_lift=l10, top10_k=k10, top20_precision=p20, top20_lift=l20, top20_k=k20)


def bootstrap_indices(groups, y, n_boot=N_BOOT, seed=0):
    rng = np.random.default_rng(seed)
    groups = np.asarray(groups); uniq = np.unique(groups)
    gidx = {g: np.where(groups == g)[0] for g in uniq}
    out = []
    for _ in range(n_boot):
        idx = np.concatenate([gidx[g] for g in rng.choice(uniq, len(uniq))])
        if y[idx].min() != y[idx].max():
            out.append(idx)
    return out


def evaluate():
    ids, X, F = load_features()
    S = compute_zero_shot_scores(X)            # scores first, without labels
    y = F[LABEL].values.astype(int)            # labels enter only now
    groups = F.gene.values
    subsets = {'overall': np.ones(len(F), bool), 'metabolic': F.is_metabolic.values.astype(bool),
               'cardiac': F.is_cardiac.values.astype(bool)}
    boots = bootstrap_indices(groups, y)

    # supervised target-grouped CV out-of-fold predictions, for contrast
    O = pd.read_csv(os.path.join(ROOT, 'results', 'oof_predictions.tsv'), sep='\t')
    assert np.array_equal(O.ti_uid.values, F.ti_uid.values)
    supervised = {
        'Supervised target-grouped CV: all public features, no indication prior (ensemble)': O['target|ours_ens_ALL_noTE|none'].values,
        'Supervised target-grouped CV: all public features + indication prior (random forest)': O['target|abl_rf_ALL_indTE|none'].values,
    }
    allscores = {**{k: S[k].values for k in S.columns}, **supervised}
    ref = allscores[REFERENCE]

    res = {'definition': 'Strictly zero-shot: no clinical-trial outcome label is used to build, scale, weight, orient or calibrate any zero-shot score.',
           'reference_baseline': REFERENCE, 'n_boot': len(boots), 'bootstrap': 'paired, resampling gene targets (clusters), fixed scores',
           'top_fraction_ties': 'boundary ties averaged over 200 random tie-breaks',
           'scores': {}, 'comparisons_vs_reference': {}}
    for name, s in allscores.items():
        grp = SCORES[name][1] if name in SCORES else 'supervised'
        res['scores'][name] = {'group': grp, 'subsets': {}}
        for sub, m in subsets.items():
            blk = metric_block(y[m], s[m])
            vals = {k: [] for k in ('auroc', 'auprc', 'top10_precision', 'top20_precision')}
            for idx in boots:
                ii = idx[m[idx]]
                if len(ii) < 10 or y[ii].min() == y[ii].max():
                    continue
                vals['auroc'].append(auroc(y[ii], s[ii])); vals['auprc'].append(auprc(y[ii], s[ii]))
                vals['top10_precision'].append(top_fraction(y[ii], s[ii], 0.10, n_tie_draws=20)[0])
                vals['top20_precision'].append(top_fraction(y[ii], s[ii], 0.20, n_tie_draws=20)[0])
            for k, v in vals.items():
                blk[k + '_ci95'] = [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
            res['scores'][name]['subsets'][sub] = blk
        if name == REFERENCE:
            continue
        comp = {}
        for sub, m in subsets.items():
            d = {'delong_p_auroc': float(delong_test(y[m], s[m], ref[m])[2])}
            for met in ('auroc', 'auprc', 'top10_precision', 'top20_precision'):
                diffs = []
                for idx in boots:
                    ii = idx[m[idx]]
                    if len(ii) < 10 or y[ii].min() == y[ii].max():
                        continue
                    if met == 'auroc':
                        diffs.append(auroc(y[ii], s[ii]) - auroc(y[ii], ref[ii]))
                    elif met == 'auprc':
                        diffs.append(auprc(y[ii], s[ii]) - auprc(y[ii], ref[ii]))
                    else:
                        fr = 0.10 if met.startswith('top10') else 0.20
                        diffs.append(top_fraction(y[ii], s[ii], fr, 20)[0] - top_fraction(y[ii], ref[ii], fr, 20)[0])
                diffs = np.array(diffs)
                point = res['scores'][name]['subsets'][sub][met] - metric_block(y[m], ref[m])[met]
                p = 2 * min((diffs <= 0).mean(), (diffs >= 0).mean())
                d[met] = dict(diff=float(point), ci_lo=float(np.percentile(diffs, 2.5)), ci_hi=float(np.percentile(diffs, 97.5)),
                              p_boot=float(max(p, 1.0 / len(diffs))))
            comp[sub] = d
        res['comparisons_vs_reference'][name] = comp

    audit = audit_columns(F.columns)
    os.makedirs(os.path.join(ROOT, 'results'), exist_ok=True)
    audit.to_csv(os.path.join(ROOT, 'results', 'zero_shot_feature_audit.tsv'), sep='\t', index=False)
    res['feature_audit_summary'] = {k: int(v) for k, v in audit.status.value_counts().items()}
    with open(os.path.join(ROOT, 'results', 'zero_shot_results.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    out = ids.copy(); out[LABEL] = y
    for name, s in allscores.items():
        out[name] = s
    out.to_csv(os.path.join(ROOT, 'results', 'zero_shot_scores.tsv'), sep='\t', index=False)
    return res


if __name__ == '__main__':
    r = evaluate()
    for name, d in r['scores'].items():
        o = d['subsets']
        print(f"{name:92s} " + '  '.join(f"{k}: {o[k]['auroc']:.4f}" for k in o))
