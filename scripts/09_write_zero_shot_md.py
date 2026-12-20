"""Write the zero-shot section into README.md and RESULTS.md from results/zero_shot_results.json
and results/zero_shot_feature_audit.tsv. Re-running replaces the existing zero-shot section."""
import json, os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, 'results', 'zero_shot_results.json')))
A = pd.read_csv(os.path.join(ROOT, 'results', 'zero_shot_feature_audit.tsv'), sep='\t')
START = '<!-- zero-shot:start -->'
END = '<!-- zero-shot:end -->'
REF = R['reference_baseline']


def f3(x): return f'{x:.3f}'
def fp(p): return f'{p:.3g}' if p >= 1e-3 else f'{p:.1e}'
def sgn(x): return f'{x:+.3f}'


def results_table():
    rows = ['| Score | Track | Overall AUROC [95% CI] | Metabolic AUROC [95% CI] | Cardiac AUROC [95% CI] | Overall AUPRC | Overall top-10% precision (lift) | Overall top-20% precision (lift) |',
            '|---|---|---|---|---|---|---|---|']
    track = {'baseline': 'Zero-shot, single source', 'fusion_minikel': 'Zero-shot fusion', 'fusion_full': 'Zero-shot fusion',
             'supervised': 'Supervised target-grouped CV'}
    for n, d in R['scores'].items():
        s = d['subsets']
        def au(k):
            b = s[k]; return f"{f3(b['auroc'])} [{f3(b['auroc_ci95'][0])}, {f3(b['auroc_ci95'][1])}]"
        o = s['overall']
        name = f'**{n}**' if n == REF else n
        rows.append(f"| {name} | {track[d['group']]} | {au('overall')} | {au('metabolic')} | {au('cardiac')} | {f3(o['auprc'])} | "
                    f"{f3(o['top10_precision'])} ({o['top10_lift']:.2f}x) | {f3(o['top20_precision'])} ({o['top20_lift']:.2f}x) |")
    return '\n'.join(rows)


def comparison_table():
    rows = ['| Score vs Minikel otg_max_prod | Overall dAUROC [95% CI], bootstrap p, DeLong p | Metabolic dAUROC [95% CI], bootstrap p, DeLong p | Cardiac dAUROC [95% CI], bootstrap p, DeLong p |',
            '|---|---|---|---|']
    for n, c in R['comparisons_vs_reference'].items():
        cells = []
        for k in ('overall', 'metabolic', 'cardiac'):
            a = c[k]['auroc']
            cells.append(f"{sgn(a['diff'])} [{sgn(a['ci_lo'])}, {sgn(a['ci_hi'])}], p={fp(a['p_boot'])}, DeLong p={fp(c[k]['delong_p_auroc'])}")
        rows.append(f'| {n} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(rows)


def subset_detail_table():
    rows = ['| Score | Subset | n | AUPRC [95% CI] | Top-10% precision (lift) | Top-20% precision (lift) |',
            '|---|---|---|---|---|---|']
    for n, d in R['scores'].items():
        for k in ('overall', 'metabolic', 'cardiac'):
            b = d['subsets'][k]
            rows.append(f"| {n} | {k} | {b['n']} | {f3(b['auprc'])} [{f3(b['auprc_ci95'][0])}, {f3(b['auprc_ci95'][1])}] | "
                        f"{f3(b['top10_precision'])} ({b['top10_lift']:.2f}x) | {f3(b['top20_precision'])} ({b['top20_lift']:.2f}x) |")
    return '\n'.join(rows)


def audit_table():
    rows = ['| Column(s) | Status | Source | Reason |', '|---|---|---|---|']
    groups = {}
    for r in A.itertuples(index=False):
        key = (r.status, r.source, r.reason)
        groups.setdefault(key, []).append(r.column)
    order = {'label': 0, 'excluded': 1, 'id': 2, 'allowed': 3}
    for (status, source, reason), cols in sorted(groups.items(), key=lambda kv: order[kv[0][0]]):
        label = ', '.join(f'`{c}`' for c in cols) if len(cols) <= 6 else f'{len(cols)} columns: ' + ', '.join(f'`{c}`' for c in cols[:3]) + ', ... (full list in `results/zero_shot_feature_audit.tsv`)'
        rows.append(f'| {label} | {status} | {source} | {reason} |')
    return '\n'.join(rows)


def sc(n, k='overall', m='auroc'):
    return R['scores'][n]['subsets'][k][m]


def cmp(n, k='overall'):
    return R['comparisons_vs_reference'][n][k]

MK = 'Zero-shot fusion, Minikel snapshot only (domain-balanced rank average)'
MKN = 'Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average)'
FULL = 'Zero-shot fusion, full non-clinical (domain-balanced rank average)'
WHITE = 'Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion)'
OT26 = 'Open Targets 26.12 genetic association (ot26_gen_anc_max)'
SUP_NP = 'Supervised target-grouped CV: all public features, no indication prior (ensemble)'
SUP = 'Supervised target-grouped CV: all public features + indication prior (random forest)'
counts = A.status.value_counts().to_dict()

section = f"""{START}
## Zero-Shot Evaluation (No Clinical Trial Training)

insitro's benchmark is **zero-shot**: models are built without any reference to clinical trial results and then evaluated on the target-indication pairs. The supervised track above is different: it trains on Phase II -> III outcomes under target-grouped cross-validation. This section adds a strictly zero-shot track so that comparisons match the zero-shot protocol.

**Definition.** A score is zero-shot if the outcome (`succ_2_3`, column `y`) is never used to build, scale, weight, orient or calibrate it. In `src/zero_shot.py`:

- every feature direction is fixed **a priori** from domain biology (stronger or more similar human genetic association, stronger constraint, tractable target class and genetically supported network neighbours are scored as positive evidence);
- composite weights are fixed a priori (one equal vote per evidence pillar) or estimated from the feature matrix alone (whitening uses the pillar correlation matrix of the features, never the labels);
- no calibration is fitted, because zero-shot scores are ranking scores;
- labels are read only after all scores exist, and only to compute metrics.

The unit tests in `tests/test_zero_shot.py` check that the scoring functions accept only the feature table, that permuting the outcome (and `ccat`) leaves every zero-shot score unchanged, and that no clinical-trial, ChEMBL or indication-history column enters the scores.

### Feature leakage audit

All {len(A)} columns of `data/processed/features_all.tsv` were audited ({counts.get('allowed', 0)} allowed, {counts.get('excluded', 0)} excluded, {counts.get('id', 0)} identifiers or cohort descriptors, 1 label). The full per-column audit is in `results/zero_shot_feature_audit.tsv`.

{audit_table()}

Key points:

- **`ccat` is direct label leakage.** It is the combined clinical development phase of the target-indication pair (Phase II / Phase III / Launched) and is an exact function of the outcome: Phase II means failure and Phase III or Launched means success for every pair in this cohort. It was never used by the supervised models, and it is excluded from the zero-shot track.
- **No ChEMBL / known-drug / clinical-precedence columns exist in the table.** The Open Targets 26.12 extraction kept only genetic datasources (GWAS credible sets, gene burden, EVA, Genomics England, Orphanet, Gene2Phenotype, ClinGen, UniProt variants); clinical precedence (ChEMBL) and Europe PMC literature were deliberately not extracted.
- **Indication-level counts** of genetically supported genes (`otg_ind_*`, `all_ind_*`) and the `orphan` flag are excluded as a conservative choice, because indication-level properties can proxy indication trial history.
- **Temporal caveat.** The Minikel et al. 2024 features come from that paper's snapshot. gnomAD constraint, Open Targets 26.12 genetic associations (release 26.12) and the STRING v12.0 / Reactome networks are current database releases, while the trial outcomes are historical, so some evidence may post-date the outcomes or reflect genes that became well studied after successful programs. The **Minikel snapshot only** fusion avoids post-2024 database features entirely.

### Zero-shot scores

- **Single non-clinical sources:** Minikel `otg_maxsim_l2g05` and `otg_max_prod`, OMIM/Mendelian, Genebass, PICCOLO, gnomAD constraint (-LOEUF), small-molecule tractability, Open Targets 26.12 genetic association, STRING network support and Reactome pathway support.
- **Minikel snapshot only fusion:** domain-balanced rank average of five pillars (OTG GWAS support, OMIM, Genebass, PICCOLO, tractability), with no post-2024 database features.
- **Minikel snapshot + network fusion:** the same plus STRING and Reactome network-support pillars.
- **Full non-clinical fusion:** all pillars above plus gnomAD constraint and Open Targets 26.12 genetic associations, combined either by domain-balanced rank average or by unsupervised whitened rank fusion.

![Zero-shot vs supervised comparison](figures/zero_shot_comparison.png)

{results_table()}

Top-fraction precision uses random tie-breaking averaged over 200 draws, because zero-shot scores are heavily tied; the reference baseline reproduces its published top-10% precision of 0.620. Confidence intervals are 2,000-resample bootstrap intervals that resample gene targets.

### Paired comparisons against the Minikel L2G x similarity baseline (otg_max_prod, overall AUROC {f3(sc(REF))})

{comparison_table()}

### AUPRC and top-fraction precision by subset

{subset_detail_table()}

### Honest summary

- **No zero-shot score beats the Minikel `otg_max_prod` baseline significantly overall.** The best zero-shot composite, the Minikel snapshot only fusion, reaches overall AUROC {f3(sc(MK))} versus {f3(sc(REF))} ({sgn(cmp(MK)['auroc']['diff'])}, bootstrap p = {fp(cmp(MK)['auroc']['p_boot'])}, DeLong p = {fp(cmp(MK)['delong_p_auroc'])}). The Open Targets 26.12 genetic association reaches {f3(sc(OT26))} ({sgn(cmp(OT26)['auroc']['diff'])}, bootstrap p = {fp(cmp(OT26)['auroc']['p_boot'])}).
- **Metabolic pairs:** the Minikel snapshot only fusion reaches AUROC {f3(sc(MK, 'metabolic'))} versus {f3(sc(REF, 'metabolic'))} ({sgn(cmp(MK, 'metabolic')['auroc']['diff'])}, bootstrap p = {fp(cmp(MK, 'metabolic')['auroc']['p_boot'])}, DeLong p = {fp(cmp(MK, 'metabolic')['delong_p_auroc'])}). This is the only significant zero-shot gain, it is confined to one subset, and the p-values are not corrected for the number of scores and subsets compared. Its top-10% precision in metabolic pairs is lower than the baseline's ({f3(sc(MK, 'metabolic', 'top10_precision'))} vs {f3(sc(REF, 'metabolic', 'top10_precision'))}).
- **Cardiac pairs:** no zero-shot score beats the baseline (Minikel snapshot only fusion {f3(sc(MK, 'cardiac'))} vs {f3(sc(REF, 'cardiac'))}, bootstrap p = {fp(cmp(MK, 'cardiac')['auroc']['p_boot'])}). Genebass is significantly worse in cardiac pairs.
- **Adding more evidence does not help zero-shot.** The fusions that add STRING/Reactome network support ({f3(sc(MKN))}), or all non-clinical pillars by rank average ({f3(sc(FULL))}) or whitened fusion ({f3(sc(WHITE))}), are at or slightly below the baseline overall. With a priori directions and equal weights, uninformative or reversed pillars dilute the genetic signal.
- **Some a priori directions are wrong on this cohort.** Reactome pathway support (AUROC {f3(sc('Reactome pathway support (net_all_reactome_top5mean)'))}) and gnomAD constraint ({f3(sc('gnomAD constraint (-LOEUF)'))}) rank successes below failures. Their directions were kept as specified a priori and not flipped after looking at the labels, as a zero-shot protocol requires.
- **Contrast with supervised target-grouped CV.** Supervised models reach AUROC {f3(sc(SUP_NP))} without the indication prior and {f3(sc(SUP))} with it, versus {f3(sc(REF))} for the baseline. That gain comes from learning weights, directions and interactions from trial outcomes of other targets, and part of it (the indication prior) reflects indication trial history. It is therefore not evidence about zero-shot performance. Under the strictly zero-shot protocol, public non-clinical features add little to the Minikel genetic-support baseline on this cohort, which is consistent with the concern that training on trial outcomes can exploit trial-history structure that a zero-shot evaluation does not have.
- **Scope.** Results use the full public Minikel et al. 2024 metabolic + cardiac cohort (918 pairs), not insitro's unpublished filtered subset, and in-silico public features only. Zero-shot here means no clinical-trial labels; it does not guarantee that database evidence predates every trial outcome (see the temporal caveat).

Reproduce: `python src/zero_shot.py`, then `python make_zero_shot_figure.py` and `python scripts/09_write_zero_shot_md.py`.
{END}"""


def insert(path, before_header):
    txt = open(path).read()
    if START in txt:
        a = txt.index(START); b = txt.index(END) + len(END)
        txt = txt[:a] + section + txt[b:]
    else:
        i = txt.index(before_header)
        txt = txt[:i] + section + '\n\n' + txt[i:]
    open(path, 'w').write(txt)


insert(os.path.join(ROOT, 'README.md'), '## Caveats')
insert(os.path.join(ROOT, 'RESULTS.md'), '## Interpretation and honest caveats')
print('zero-shot section written')
