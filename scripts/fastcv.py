"""Fast leak-free CV engine for the insitro trial-success benchmark.

Same protocol as cvlib.py (outer repeated 5-fold CV; indication target-encoding computed out-of-fold on
inner folds of the outer-training set; Platt / isotonic calibrators fit on inner out-of-fold predictions of
the outer-training set), but
  * grouping scheme is selectable: 'target' (gene), 'indication' (MeSH id), 'component' (connected
    components of the target-indication bipartite graph -> target AND indication disjoint), 'random'
  * inner splits and target-encodings are cached per (scheme, seed, fold) and reused across models
  * numpy-based imputation; single-threaded models (n_jobs=1)
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier, ExtraTreesClassifier
from sklearn.isotonic import IsotonicRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from lightgbm import LGBMClassifier

F = pd.read_csv('data/processed/features_all.tsv', sep='\t')
F['is_metabolic'] = F.is_metabolic.astype(int); F['is_cardiac'] = F.is_cardiac.astype(int)
y = F.y.values.astype(int)

def _components(df):
    parent = {}
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for g, i in zip(df.gene, df.indication_mesh_id):
        a, b = 'g:' + str(g), 'i:' + str(i)
        parent.setdefault(a, a); parent.setdefault(b, b)
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    return np.array([find('g:' + str(g)) for g in df.gene])
F['component'] = _components(F)

GROUPS = {'target': F.gene.values, 'indication': F.indication_mesh_id.values,
          'component': F.component.values, 'random': None}

OTG = [c for c in F.columns if c.startswith('otg_') and not c.startswith('otg_ind_')]
OTHER = [c for c in F.columns if c.startswith(('omim_', 'genebass_', 'piccolo_'))]
GENE = ['loeuf', 'oe_lof', 'lof_z', 'oe_mis', 'mis_z', 'oe_syn'] + [c for c in F.columns if c.startswith('gl_')]
OT26 = [c for c in F.columns if c.startswith(('ot26_', 'gb_')) and c != 'ot26_mapped']
NET = [c for c in F.columns if c.startswith(('net_', 'otg_ind_', 'all_ind_'))]
AREA = ['is_metabolic', 'is_cardiac']
FEATURE_SETS = {'OTG': OTG, 'OTG+OTHER': OTG + OTHER, 'OTG+OTHER+GENE': OTG + OTHER + GENE,
                'OTG+OTHER+GENE+OT26': OTG + OTHER + GENE + OT26, 'NET': NET,
                'OTG+OTHER+NET': OTG + OTHER + NET, 'ALL': OTG + OTHER + GENE + OT26 + NET, 'AREA': AREA}
MATS = {k: F[v].astype(float).values for k, v in FEATURE_SETS.items()}
IND = F.indication_mesh_id.values

def make_model(kind, seed):
    if kind == 'lr': return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, solver='liblinear', max_iter=5000))
    if kind == 'hgb': return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200, l2_regularization=1.0, min_samples_leaf=20, random_state=seed)
    if kind == 'lgbm': return LGBMClassifier(n_estimators=200, learning_rate=0.05, num_leaves=7, min_child_samples=20, colsample_bytree=0.6, reg_lambda=5.0, random_state=seed, n_jobs=1, verbose=-1)
    if kind == 'rf': return RandomForestClassifier(n_estimators=300, min_samples_leaf=5, random_state=seed, n_jobs=1)
    if kind == 'et': return ExtraTreesClassifier(n_estimators=300, min_samples_leaf=5, random_state=seed, n_jobs=1)
    raise ValueError(kind)

def _logit(p):
    p = np.clip(p, 1e-6, 1 - 1e-6); return np.log(p / (1 - p)).reshape(-1, 1)
class Platt:
    def fit(self, p, yy): self.lr = LogisticRegression(C=1e6, max_iter=2000).fit(_logit(p), yy); return self
    def predict(self, p): return self.lr.predict_proba(_logit(p))[:, 1]
class Iso:
    def fit(self, p, yy): self.ir = IsotonicRegression(out_of_bounds='clip', y_min=0.01, y_max=0.99).fit(p, yy); return self
    def predict(self, p): return self.ir.predict(p)

def splits(idx, yy, seed, scheme, k=5):
    if scheme == 'random':
        return list(StratifiedKFold(k, shuffle=True, random_state=seed).split(idx, yy))
    g = GROUPS[scheme][idx]
    return list(StratifiedGroupKFold(k, shuffle=True, random_state=seed).split(idx, yy, g))

def outer_splits(seed, scheme):
    return splits(np.arange(len(F)), y, seed, scheme)

def te_fit(keys, yy, m):
    mu = yy.mean()
    st = pd.DataFrame({'c': keys, 'y': yy}).groupby('c').y.agg(['sum', 'count'])
    return ((st['sum'] + m * mu) / (st['count'] + m)).to_dict(), mu

def te_apply(enc, keys, mu):
    return np.array([enc.get(k, mu) for k in keys])

_CACHE = {}
M_TE = 5
def fold_prep(scheme, seed, fi, tr):
    """Inner splits of outer-train + indication TE columns (inner-OOF for train rows)."""
    key = (scheme, seed, fi)
    if key in _CACHE: return _CACHE[key]
    ytr = y[tr]
    inner = splits(tr, ytr, seed + 100, scheme)
    te_tr = np.zeros(len(tr))
    for itr, iva in inner:
        enc, mu = te_fit(IND[tr][itr], ytr[itr], M_TE)
        te_tr[iva] = te_apply(enc, IND[tr][iva], mu)
    enc, mu = te_fit(IND[tr], ytr, M_TE)
    inner_cal = splits(tr, ytr, seed + 7, scheme)
    _CACHE[key] = dict(inner_te=te_tr, enc=enc, mu=mu, inner_cal=inner_cal)
    return _CACHE[key]

def _impute(Xtr, Xte):
    med = np.nanmedian(Xtr, axis=0); med = np.where(np.isnan(med), 0.0, med)
    Xtr = np.where(np.isnan(Xtr), med, Xtr); Xte = np.where(np.isnan(Xte), med, Xte)
    return Xtr, Xte

def fit_predict(scheme, seed, fi, tr, te, spec):
    if spec is None:
        p = np.full(len(te), y[tr].mean()); return {'none': p, 'platt': p, 'isotonic': p}
    if isinstance(spec, tuple):  # fixed score
        s = np.asarray(spec[1], float)
        return {'none': s[te], 'platt': Platt().fit(s[tr], y[tr]).predict(s[te]), 'isotonic': Iso().fit(s[tr], y[tr]).predict(s[te])}
    fp = fold_prep(scheme, seed, fi, tr)
    members = spec.get('members', [spec.get('model', 'hgb')])
    use_te = spec.get('te', False)
    base_tr = MATS[spec['features']][tr]; base_te = MATS[spec['features']][te]
    if use_te:
        base_tr = np.column_stack([base_tr, fp['inner_te']])
        base_te = np.column_stack([base_te, te_apply(fp['enc'], IND[te], fp['mu'])])
    ytr = y[tr]
    inner_pred = np.zeros(len(tr))
    for itr, iva in fp['inner_cal']:
        A = base_tr[itr].copy(); B = base_tr[iva].copy()
        if use_te:  # encoding for inner-train rows must be OOF within the inner-train set; inner-val rows encoded from inner-train
            keys_in = IND[tr][itr]
            sub = splits(tr[itr], ytr[itr], seed + 100, scheme)
            col = np.zeros(len(itr))
            for a, b in sub:
                e, m = te_fit(keys_in[a], ytr[itr][a], M_TE); col[b] = te_apply(e, keys_in[b], m)
            A[:, -1] = col
            e, m = te_fit(keys_in, ytr[itr], M_TE); B[:, -1] = te_apply(e, IND[tr][iva], m)
        A, B = _impute(A, B)
        inner_pred[iva] = np.mean([make_model(k, seed).fit(A, ytr[itr]).predict_proba(B)[:, 1] for k in members], axis=0)
    A, B = _impute(base_tr.copy(), base_te.copy())
    p = np.mean([make_model(k, seed).fit(A, ytr).predict_proba(B)[:, 1] for k in members], axis=0)
    return {'none': p, 'platt': Platt().fit(inner_pred, ytr).predict(p), 'isotonic': Iso().fit(inner_pred, ytr).predict(p)}

def run(spec, seeds, scheme):
    acc = {k: np.zeros(len(F)) for k in ['none', 'platt', 'isotonic']}
    for seed in seeds:
        for fi, (tr, te) in enumerate(outer_splits(seed, scheme)):
            out = fit_predict(scheme, seed, fi, tr, te, spec)
            for k in acc: acc[k][te] += out[k] / len(seeds)
    return acc
