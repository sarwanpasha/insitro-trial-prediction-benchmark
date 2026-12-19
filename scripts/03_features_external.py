"""External public gene/genetics features:
- Open Targets Platform 26.12: target constraint (gnomAD LOEUF etc.), target class, MeSH->disease mapping (dbXRefs),
  genetic-evidence associations by datasource (gwas_credible_sets, gene_burden, eva, genomics_england, orphanet,
  gene2phenotype, clingen, uniprot_variants) propagated to ancestor diseases, gene-burden evidence direction.
- Minikel gene lists (druggability / tractability classes).
Excluded on purpose (label leakage): clinical_precedence (ChEMBL drug indications), europepmc literature.
"""
import pandas as pd, numpy as np
OT = 'data/external/ot26.12'
F = pd.read_csv('data/processed/features_minikel.tsv', sep='\t')

# ---------- target annotation + constraint
t = pd.read_parquet(f'{OT}/target/00000000.parquet', columns=['id', 'approvedSymbol', 'biotype', 'constraint', 'targetClass', 'symbolSynonyms', 'obsoleteSymbols'])
t = t[t.biotype == 'protein_coding'].copy()
def cons(c, typ, key):
    if c is None: return np.nan
    for e in c:
        if e['constraintType'] == typ: return e[key]
    return np.nan
for typ, key, name in [('lof', 'oeUpper', 'loeuf'), ('lof', 'oe', 'oe_lof'), ('lof', 'score', 'lof_z'),
                       ('mis', 'oe', 'oe_mis'), ('mis', 'score', 'mis_z'), ('syn', 'oe', 'oe_syn')]:
    t[name] = [cons(c, typ, key) for c in t.constraint]
sym2id = dict(zip(t.approvedSymbol, t.id))
syn = {}
for _, r in t.iterrows():
    for col in ['symbolSynonyms', 'obsoleteSymbols']:
        v = r[col]
        if v is None: continue
        for e in v:
            syn.setdefault(e['label'] if isinstance(e, dict) else e, r.id)
F['ensg'] = F.gene.map(lambda g: sym2id.get(g, syn.get(g)))
F = F.merge(t[['id', 'loeuf', 'oe_lof', 'lof_z', 'oe_mis', 'mis_z', 'oe_syn']], left_on='ensg', right_on='id', how='left').drop(columns='id')
def tclass(v):
    if v is None: return set()
    return set(e['level1'] if isinstance(e, dict) and 'level1' in e else str(e) for e in v)
tc = dict(zip(t.id, t.targetClass.map(tclass)))
F['ot_target_class'] = F.ensg.map(lambda e: ';'.join(sorted(tc.get(e, set()))) if isinstance(e, str) else '')

# druggability gene lists from Minikel repo
for gl in ['ab_tractable', 'sm_tractable', 'enzymes', 'kinases', 'ion_channels', 'rhodop_gpcr', 'nuclear_receptors', 'transporters', 'catalytic_receptors']:
    genes = set(pd.read_csv(f'data/genetic_support/data/gene_lists/{gl}.tsv', header=None)[0])
    F[f'gl_{gl}'] = F.gene.isin(genes).astype(int)

# ---------- MeSH -> OT disease mapping
d = pd.read_parquet(f'{OT}/disease/00000000.parquet', columns=['id', 'name', 'dbXRefs', 'ancestors'])
mesh2dis = {}
for _, r in d.iterrows():
    if r.dbXRefs is None: continue
    for x in r.dbXRefs:
        if x.startswith('MESH:'):
            mesh2dis.setdefault(x.split(':', 1)[1], set()).add(r.id)
anc = {r.id: set(r.ancestors) if r.ancestors is not None else set() for _, r in d.iterrows()}
inds = F.indication_mesh_id.unique()
mapped = {m: mesh2dis.get(m, set()) for m in inds}
print('indications', len(inds), 'mapped to >=1 OT disease', sum(len(v) > 0 for v in mapped.values()))
# disease -> set of ancestor diseases incl itself
def with_anc(ds):
    out = set(ds)
    for x in ds: out |= anc.get(x, set())
    return out

# ---------- OT genetic associations
GEN = ['gwas_credible_sets', 'gene_burden', 'eva', 'genomics_england', 'orphanet', 'gene2phenotype', 'clingen', 'uniprot_variants']
a = pd.read_parquet(f'{OT}/association_by_datasource_direct', columns=['diseaseId', 'targetId', 'aggregationValue', 'associationScore', 'evidenceCount'])
a = a[a.aggregationValue.isin(GEN)]
print('genetic assoc rows', len(a), a.aggregationValue.value_counts().to_dict())
targets = set(F.ensg.dropna())
a = a[a.targetId.isin(targets)]
# index: (target, disease) -> {datasource: score}
idx = {}
for r in a.itertuples(index=False):
    idx.setdefault((r.targetId, r.diseaseId), {})[r.aggregationValue] = (r.associationScore, r.evidenceCount)
# diseases associated with each target (for ancestor propagation: association is stored at the disease itself only (direct))
by_t = {}
for (tg, ds), v in idx.items():
    by_t.setdefault(tg, []).append((ds, v))

rows = []
for r in F.itertuples(index=False):
    o = {'ti_uid': r.ti_uid}
    ds_direct = mapped.get(r.indication_mesh_id, set())
    ds_anc = with_anc(ds_direct)
    best = {g: 0.0 for g in GEN}; best_anc = {g: 0.0 for g in GEN}; cnt = {g: 0 for g in GEN}
    for ds, v in by_t.get(r.ensg, []):
        in_direct = ds in ds_direct
        # ancestor propagation: the associated disease is an ancestor? We want evidence on the indication or its descendants/ancestors.
        in_anc = ds in ds_anc or bool(anc.get(ds, set()) & ds_direct)
        for g, (s, c) in v.items():
            if in_direct:
                best[g] = max(best[g], s); cnt[g] += c
            if in_anc:
                best_anc[g] = max(best_anc[g], s)
    for g in GEN:
        o[f'ot26_{g}_direct'] = best[g]
        o[f'ot26_{g}_anc'] = best_anc[g]
    o['ot26_gen_direct_max'] = max(best.values())
    o['ot26_gen_anc_max'] = max(best_anc.values())
    o['ot26_n_gen_sources_anc'] = sum(v > 0 for v in best_anc.values())
    o['ot26_mapped'] = int(len(ds_direct) > 0)
    rows.append(o)
E = pd.DataFrame(rows)
F = F.merge(E, on='ti_uid', how='left')

# ---------- gene burden direction (LoF protective vs risk)
gb = pd.read_parquet(f'{OT}/evidence_gene_burden/00000000.parquet', columns=['targetId', 'diseaseId', 'directionOnTarget', 'directionOnTrait', 'score', 'beta'])
gb = gb[gb.targetId.isin(targets)]
rows = []
for r in F.itertuples(index=False):
    ds_direct = mapped.get(r.indication_mesh_id, set())
    ds_anc = with_anc(ds_direct)
    s = gb[(gb.targetId == r.ensg)]
    s = s[s.diseaseId.isin(ds_anc) | s.diseaseId.map(lambda x: bool(anc.get(x, set()) & ds_direct))]
    rows.append({'ti_uid': r.ti_uid, 'gb_n': len(s), 'gb_max_score': s.score.max() if len(s) else 0.0,
                 'gb_lof_protect': int((s.directionOnTarget == 'LoF').any() and ((s.directionOnTrait == 'protect') | (s.beta < 0)).any()) if len(s) else 0})
F = F.merge(pd.DataFrame(rows), on='ti_uid', how='left')
F.to_csv('data/processed/features_all.tsv', sep='\t', index=False)
print(F.shape)
from sklearn.metrics import roc_auc_score
cols = [c for c in F.columns if c.startswith(('ot26_', 'gb_', 'gl_', 'loeuf', 'oe_', 'lof_z', 'mis_z'))]
for c in cols:
    x = F[c].astype(float); ok = x.notna()
    if x[ok].nunique() < 2: continue
    print(f'{c:40s} n_nonzero {(x > 0).sum():4d}  AUROC {roc_auc_score(F.y[ok], x[ok]):.3f}')
