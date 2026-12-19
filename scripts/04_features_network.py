"""Pathway / PPI guilt-by-association features (no outcome labels used).
For each indication I and gene G:
  gs(g, I) = genetic support of gene g for indication I =
     (a) OTG: max over OTG associations of gene g of comb_norm(assoc trait, I) among associations with L2G share >= 0.5 (Minikel rule)
     (b) ALL: same but including OMIM / Genebass / PICCOLO
  network features: support of G's STRING neighbours / Reactome pathway co-members / shared associated traits.
"""
import pandas as pd, numpy as np, zipfile, io
D = 'data/genetic_support/data'
F = pd.read_csv('data/processed/features_all.tsv', sep='\t')
inds = F.indication_mesh_id.unique()

assoc = pd.read_csv(f'{D}/assoc.tsv.gz', sep='\t', low_memory=False)
sim = pd.read_csv(f'{D}/sim.tsv.gz', sep='\t')
print('assoc', assoc.shape, 'sim', sim.shape)
sim_i = sim[sim.meshcode_a.isin(inds) | sim.meshcode_b.isin(inds)]
# build dict (mesh_a, mesh_b) -> sim, symmetric; identical mesh -> 1
sd = {}
for a, b, s in zip(sim.meshcode_a.values, sim.meshcode_b.values, sim.comb_norm.values):
    sd[(a, b)] = s

def support_table(sources, l2g=True):
    A = assoc[assoc.source.isin(sources)]
    if l2g:
        A = A[(A.source != 'OTG') | (A.l2g_share >= 0.5)]
    A = A[['gene', 'mesh_id']].dropna().drop_duplicates()
    rows = []
    traits = set(A.mesh_id)
    for I in inds:
        # similarity of I to every trait
        sims = {}
        for t in traits:
            if t == I: sims[t] = 1.0
            else:
                s = sd.get((I, t), sd.get((t, I)))
                if s is not None and s >= 0.3: sims[t] = s
        sub = A[A.mesh_id.isin(sims.keys())].copy()
        sub['s'] = sub.mesh_id.map(sims)
        g = sub.groupby('gene').s.max()
        rows.append(pd.DataFrame({'indication_mesh_id': I, 'gene': g.index, 'gs': g.values}))
    return pd.concat(rows, ignore_index=True)

gs_otg = support_table(['OTG'])
gs_all = support_table(['OTG', 'OMIM', 'Genebass', 'PICCOLO'])
gs_otg.to_parquet('data/processed/gene_indication_support_otg.parquet', index=False)
gs_all.to_parquet('data/processed/gene_indication_support_all.parquet', index=False)
print(gs_otg.shape, gs_all.shape)

# check consistency with merge2-derived otg_maxsim_l2g05
chk = F.merge(gs_otg, on=['indication_mesh_id', 'gene'], how='left')
print('corr with otg_maxsim_l2g05', np.corrcoef(chk.gs.fillna(0), chk.otg_maxsim_l2g05)[0, 1], 'mean abs diff', (chk.gs.fillna(0) - chk.otg_maxsim_l2g05).abs().mean())
