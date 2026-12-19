import pandas as pd, numpy as np, zipfile
F = pd.read_csv('data/processed/features_all.tsv', sep='\t')
GS = {'otg': pd.read_parquet('data/processed/gene_indication_support_otg.parquet'),
      'all': pd.read_parquet('data/processed/gene_indication_support_all.parquet')}

# STRING
info = pd.read_csv('data/external/string/9606.protein.info.v12.0.txt.gz', sep='\t')
p2g = dict(zip(info['#string_protein_id'], info.preferred_name))
L = pd.read_csv('data/external/string/9606.protein.links.v12.0.txt.gz', sep=' ')
L['g1'] = L.protein1.map(p2g); L['g2'] = L.protein2.map(p2g)
L = L.dropna()
NB = {}
for thr in [400, 700, 900]:
    s = L[L.combined_score >= thr]
    nb = s.groupby('g1').g2.apply(set).to_dict()
    NB[thr] = nb
    print('STRING thr', thr, 'genes', len(nb), 'edges', len(s))

# Reactome
z = zipfile.ZipFile('data/external/reactome/ReactomePathways.gmt.zip')
gmt = [n for n in z.namelist() if n.endswith('.gmt')][0]
path2genes = {}; gene2paths = {}
for line in z.read(gmt).decode().splitlines():
    parts = line.split('\t')
    if len(parts) < 4 or not parts[1].startswith('R-HSA'): continue
    genes = set(parts[3:])
    if len(genes) > 500: continue  # skip very broad pathways
    path2genes[parts[1]] = genes
    for g in genes: gene2paths.setdefault(g, set()).add(parts[1])
print('reactome pathways', len(path2genes), 'genes', len(gene2paths))
def reactome_nb(g):
    out = set()
    for p in gene2paths.get(g, ()):
        out |= path2genes[p]
    out.discard(g)
    return out

# shared-trait neighbours: genes that share >=1 associated trait (OTG L2G>=0.5 or any source) with the gene
assoc = pd.read_csv('data/genetic_support/data/assoc.tsv.gz', sep='\t', usecols=['gene', 'mesh_id', 'source', 'l2g_share'], low_memory=False)
A = assoc[(assoc.source != 'OTG') | (assoc.l2g_share >= 0.5)][['gene', 'mesh_id']].dropna().drop_duplicates()
trait2genes = A.groupby('mesh_id').gene.apply(set).to_dict()
gene2traits = A.groupby('gene').mesh_id.apply(set).to_dict()
def trait_nb(g):
    out = set()
    for t in gene2traits.get(g, ()):
        gs = trait2genes[t]
        if len(gs) <= 200: out |= gs
    out.discard(g)
    return out

feat = F[['ti_uid', 'gene', 'indication_mesh_id']].copy()
for key, gs in GS.items():
    gmap = {I: dict(zip(s.gene, s.gs)) for I, s in gs.groupby('indication_mesh_id')}
    def nb_stats(neigh_fn, prefix):
        res = []
        for r in F.itertuples(index=False):
            gm = gmap.get(r.indication_mesh_id, {})
            nb = neigh_fn(r.gene)
            vals = np.array([gm.get(n, 0.0) for n in nb]) if len(nb) else np.array([])
            if len(vals) == 0:
                res.append((0, 0.0, 0.0, 0.0, 0.0, 0))
            else:
                srt = np.sort(vals)[::-1]
                res.append((len(vals), vals.max(), srt[:5].mean(), (vals >= 0.8).sum(), (vals >= 0.8).mean(), int((vals >= 0.5).sum())))
        cols = ['n', 'max', 'top5mean', 'n_supp08', 'frac_supp08', 'n_supp05']
        return pd.DataFrame(res, columns=[f'{prefix}_{c}' for c in cols])
    parts = [nb_stats(lambda g, t=t: NB[t].get(g, set()), f'net_{key}_string{t}') for t in [400, 700, 900]]
    parts.append(nb_stats(reactome_nb, f'net_{key}_reactome'))
    parts.append(nb_stats(trait_nb, f'net_{key}_sharedtrait'))
    # indication-level: how many genes in genome are supported for this indication (genetic tractability of indication)
    ind_stats = gs.groupby('indication_mesh_id').gs.agg(ind_n_genes_supp08=lambda s: (s >= 0.8).sum(), ind_n_genes_supp05=lambda s: (s >= 0.5).sum())
    feat = pd.concat([feat] + parts, axis=1).merge(ind_stats.add_prefix(f'{key}_'), left_on='indication_mesh_id', right_index=True, how='left') if key == 'otg' else pd.concat([feat] + parts, axis=1).merge(ind_stats.add_prefix(f'{key}_'), left_on='indication_mesh_id', right_index=True, how='left')
F2 = F.merge(feat.drop(columns=['gene', 'indication_mesh_id']), on='ti_uid', how='left')
F2.to_csv('data/processed/features_all.tsv', sep='\t', index=False)
from sklearn.metrics import roc_auc_score
cols = [c for c in F2.columns if c.startswith(('net_', 'otg_ind_', 'all_ind_'))]
for c in cols:
    x = F2[c].astype(float)
    print(f'{c:40s} AUROC {roc_auc_score(F2.y, x):.3f}  met {roc_auc_score(F2.y[F2.is_metabolic], x[F2.is_metabolic]):.3f}  card {roc_auc_score(F2.y[F2.is_cardiac], x[F2.is_cardiac]):.3f}')
