"""Per-T-I genetic evidence features from the Minikel et al. release (Open Targets Genetics Dec-2021 era L2G,
plus OMIM / Genebass / PICCOLO). All features are functions of the evidence tables only (no outcome labels)."""
import pandas as pd, numpy as np
coh = pd.read_csv('data/processed/cohort.tsv', sep='\t')
m = pd.read_parquet('data/processed/cohort_evidence.parquet')
m['sim'] = m.comb_norm.fillna(0)
m['share'] = m.l2g_share

def agg_otg(g):
    o = {}
    sim, sh = g.sim.values, g.share.fillna(0).values
    prod = sim * sh
    o['otg_n'] = len(g)
    o['otg_max_sim'] = sim.max()
    o['otg_max_share'] = sh.max()
    o['otg_max_prod'] = prod.max()
    # share at the most similar association
    o['otg_share_at_maxsim'] = sh[np.argmax(sim)]
    o['otg_sim_at_maxshare'] = sim[np.argmax(sh)]
    for s in [0.5, 0.8, 0.9, 1.0]:
        k = sim >= s - 1e-9
        o[f'otg_maxshare_sim{s}'] = sh[k].max() if k.any() else 0.0
        o[f'otg_n_sim{s}'] = int(k.sum())
        o[f'otg_n_sim{s}_share05'] = int((k & (sh >= 0.5)).sum())
    for t in [0.1, 0.25, 0.5, 0.75]:
        k = sh >= t
        o[f'otg_maxsim_share{t}'] = sim[k].max() if k.any() else 0.0
    k = sh >= 0.5
    o['otg_maxsim_l2g05'] = sim[k].max() if k.any() else 0.0   # Minikel default genetic support score
    o['otg_gensup_l2g05'] = float(o['otg_maxsim_l2g05'] >= 0.8)
    o['otg_mean_top3_prod'] = np.sort(prod)[::-1][:3].mean()
    o['otg_sum_prod'] = prod.sum()
    o['otg_n_assoc_traits'] = g.assoc_mesh_id.nunique()
    # rank-1 gene
    k = g.l2g_rank.values == 1
    o['otg_maxsim_rank1'] = sim[k].max() if k.any() else 0.0
    # best association's properties
    j = np.argmax(prod)
    o['otg_best_year'] = g.assoc_year.values[j]
    o['otg_best_absbeta'] = g.abs_beta.values[j]
    o['otg_best_maf'] = g.maf.values[j]
    kk = sim >= 0.8
    o['otg_max_absbeta_sim08'] = np.nanmax(g.abs_beta.values[kk]) if kk.any() and np.isfinite(g.abs_beta.values[kk]).any() else np.nan
    o['otg_min_maf_sim08'] = np.nanmin(g.maf.values[kk]) if kk.any() and np.isfinite(g.maf.values[kk]).any() else np.nan
    for src in ['catalog', 'finngen', 'neale']:
        ks = (g.gwas_src.values == src) & k
        o[f'otg_maxsim_{src}_l2g05'] = sim[ks].max() if ks.any() else 0.0
    return pd.Series(o)

otg = m[m.assoc_source == 'OTG'].groupby('ti_uid').apply(agg_otg)

def agg_other(g):
    o = {}
    for src in ['OMIM', 'Genebass', 'PICCOLO']:
        s = g[g.assoc_source == src]
        o[f'{src.lower()}_max_sim'] = s.sim.max() if len(s) else 0.0
        o[f'{src.lower()}_n_sim08'] = int((s.sim >= 0.8).sum())
    s = g[g.assoc_source == 'PICCOLO']
    o['piccolo_max_h4'] = s.pic_h4.max() if len(s) and s.pic_h4.notna().any() else 0.0
    s = g[g.assoc_source == 'OMIM']
    o['omim_any_lof'] = float(s.assoc_info.fillna('').str.contains('LoF|loss', case=False).any())
    return pd.Series(o)

oth = m[m.assoc_source.isin(['OMIM', 'Genebass', 'PICCOLO'])].groupby('ti_uid').apply(agg_other)

F = coh[['ti_uid', 'gene', 'indication_mesh_id', 'indication_mesh_term', 'area', 'is_metabolic', 'is_cardiac',
         'genetic_insight', 'ccat', 'orphan', 'y']].set_index('ti_uid')
F = F.join(otg).join(oth)
feat_cols = [c for c in F.columns if c.split('_')[0] in ('otg', 'omim', 'genebass', 'piccolo')]
F[feat_cols] = F[feat_cols].fillna(0)
F['has_otg'] = (F.otg_n > 0).astype(int)
F.reset_index().to_csv('data/processed/features_minikel.tsv', sep='\t', index=False)
print(F.shape, len(feat_cols))
print(F[['otg_maxsim_l2g05', 'otg_max_sim', 'otg_max_prod', 'omim_max_sim', 'genebass_max_sim', 'piccolo_max_sim']].describe().T)
print('gensup rate', F.otg_gensup_l2g05.mean(), 'by y', F.groupby('y').otg_gensup_l2g05.mean().to_dict())
