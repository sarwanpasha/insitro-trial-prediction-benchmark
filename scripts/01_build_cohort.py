"""Build the Phase II -> III target-indication (T-I) cohort from Minikel et al. 2024 public data
(github.com/ericminikel/genetic_support) and aggregate per-T-I genetic-evidence features."""
import pandas as pd, numpy as np, os
D = 'data/genetic_support/data'
os.makedirs('data/processed', exist_ok=True)

pp = pd.read_csv(f'{D}/pp.tsv', sep='\t')
ind = pd.read_csv(f'{D}/indic.tsv', sep='\t')
pp = pp.merge(ind[['indication_mesh_id', 'areas', 'genetic_insight', 'n_targets', 'n_gwas_loci', 'n_omimtcga_genes']],
              on='indication_mesh_id', how='left')
areas = pp.areas.fillna('').str.split(', ')
pp['is_metabolic'] = areas.apply(lambda a: 'metabolic' in a)
pp['is_cardiac'] = areas.apply(lambda a: 'cardiovascular' in a)
coh = pp[pp.succ_2_3.notna() & (pp.is_metabolic | pp.is_cardiac)].copy()
coh['y'] = coh.succ_2_3.astype(int)
coh['area'] = np.where(coh.is_metabolic & coh.is_cardiac, 'both', np.where(coh.is_metabolic, 'metabolic', 'cardiac'))
print('cohort', len(coh), 'positives', coh.y.sum())
print(coh.groupby('area').y.agg(['count', 'sum']))
print('unique targets', coh.gene.nunique(), 'indications', coh.indication_mesh_id.nunique())
for a, f in [('metabolic', 'is_metabolic'), ('cardiac', 'is_cardiac')]:
    s = coh[coh[f]]
    print(a, len(s), int(s.y.sum()), 'indications', s.indication_mesh_id.nunique(), 'targets', s.gene.nunique())

# ---- genetic evidence rows for cohort T-I pairs
cols = ['ti_uid', 'gene', 'indication_mesh_id', 'arow', 'assoc_mesh_id', 'assoc_source', 'assoc_info',
        'assoc_year', 'pic_h4', 'af_gnomad_nfe', 'l2g_share', 'l2g_rank', 'comb_norm']
m = pd.read_csv(f'{D}/merge2.tsv.gz', sep='\t', usecols=cols, low_memory=False)
m = m[m.ti_uid.isin(coh.ti_uid) & m.assoc_source.notna()].copy()
assoc = pd.read_csv(f'{D}/assoc.tsv.gz', sep='\t', usecols=['arow', 'pval', 'beta', 'odds_ratio', 'original_link'], low_memory=False)
m = m.merge(assoc, on='arow', how='left')
m['abs_beta'] = m.beta.abs()
m['abs_log_or'] = np.log(m.odds_ratio.where(m.odds_ratio > 0)).abs()
m['maf'] = np.minimum(m.af_gnomad_nfe, 1 - m.af_gnomad_nfe)
m['gwas_src'] = np.select([m.original_link.fillna('').str.contains('GCST'),
                           m.original_link.fillna('').str.contains('FINNGEN'),
                           m.original_link.fillna('').str.contains('NEALE')],
                          ['catalog', 'finngen', 'neale'], 'other')
print('evidence rows', len(m)); print(m.assoc_source.value_counts())
coh.to_csv('data/processed/cohort.tsv', sep='\t', index=False)
m.to_parquet('data/processed/cohort_evidence.parquet', index=False)
