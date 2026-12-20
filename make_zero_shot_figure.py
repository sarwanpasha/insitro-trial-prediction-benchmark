"""Zero-shot vs supervised comparison figure (300 DPI) from results/zero_shot_results.json."""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(ROOT, 'results', 'zero_shot_results.json')))
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 19, 'axes.titlesize': 24, 'axes.labelsize': 21,
                     'xtick.labelsize': 18, 'ytick.labelsize': 19, 'legend.fontsize': 18, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.linewidth': 1.3})

SHORT = {
    'Minikel genetic-support score (otg_maxsim_l2g05)': 'Minikel genetic support (otg_maxsim_l2g05)',
    'Minikel L2G x similarity score (otg_max_prod)': 'Minikel L2G x similarity (otg_max_prod), reference',
    'OMIM / Mendelian similarity (omim_max_sim)': 'OMIM / Mendelian similarity',
    'Genebass similarity (genebass_max_sim)': 'Genebass similarity',
    'PICCOLO similarity (piccolo_max_sim)': 'PICCOLO similarity',
    'gnomAD constraint (-LOEUF)': 'gnomAD constraint (-LOEUF)',
    'Small-molecule tractability (gl_sm_tractable)': 'Small-molecule tractability',
    'Open Targets 26.12 genetic association (ot26_gen_anc_max)': 'Open Targets 26.12 genetic association',
    'STRING network support (net_all_string700_top5mean)': 'STRING network support',
    'Reactome pathway support (net_all_reactome_top5mean)': 'Reactome pathway support',
    'Zero-shot fusion, Minikel snapshot only (domain-balanced rank average)': 'Zero-shot fusion: Minikel snapshot only',
    'Zero-shot fusion, Minikel snapshot + STRING/Reactome network (domain-balanced rank average)': 'Zero-shot fusion: Minikel snapshot + network',
    'Zero-shot fusion, full non-clinical (domain-balanced rank average)': 'Zero-shot fusion: full non-clinical, rank average',
    'Zero-shot fusion, full non-clinical (unsupervised whitened rank fusion)': 'Zero-shot fusion: full non-clinical, whitened',
    'Supervised target-grouped CV: all public features, no indication prior (ensemble)': 'Supervised CV: all features, no indication prior',
    'Supervised target-grouped CV: all public features + indication prior (random forest)': 'Supervised CV: all features + indication prior',
}
COLORS = {'baseline': '#8c8c8c', 'fusion_minikel': '#2a9d8f', 'fusion_full': '#1f6f8b', 'supervised': '#c8553d'}
names = list(SHORT)
fig, axes = plt.subplots(1, 3, figsize=(30, 13.5), sharey=True)
titles = {'overall': 'Overall (n = 918)', 'metabolic': 'Metabolic (n = 359)', 'cardiac': 'Cardiac (n = 561)'}
ypos = np.arange(len(names))[::-1]
for ax, sub in zip(axes, ['overall', 'metabolic', 'cardiac']):
    for yp, n in zip(ypos, names):
        b = R['scores'][n]['subsets'][sub]
        g = R['scores'][n]['group']
        lo, hi = b['auroc_ci95']
        ax.barh(yp, b['auroc'] - 0.35, left=0.35, color=COLORS[g], height=0.72, zorder=2,
                edgecolor='black' if n == R['reference_baseline'] else 'none', linewidth=2.2)
        ax.plot([lo, hi], [yp, yp], color='black', lw=2.2, zorder=3)
        ax.plot([lo, lo], [yp - 0.18, yp + 0.18], color='black', lw=2.2, zorder=3)
        ax.plot([hi, hi], [yp - 0.18, yp + 0.18], color='black', lw=2.2, zorder=3)
        ax.text(max(hi, b['auroc']) + 0.008, yp, f"{b['auroc']:.3f}", va='center', ha='left', fontsize=17)
    ref = R['scores'][R['reference_baseline']]['subsets'][sub]['auroc']
    ax.axvline(ref, color='#333333', ls='--', lw=1.8, zorder=1)
    ax.axvline(0.5, color='#999999', ls=':', lw=1.8, zorder=1)
    ax.set_xlim(0.35, 0.92)
    ax.set_xlabel('AUROC (95% target-clustered bootstrap CI)')
    ax.set_title(titles[sub], pad=14)
    ax.grid(axis='x', color='#dddddd', zorder=0)
axes[0].set_yticks(ypos)
axes[0].set_yticklabels([SHORT[n] for n in names])
handles = [Patch(color=COLORS['baseline'], label='Zero-shot single evidence source'),
           Patch(color=COLORS['fusion_minikel'], label='Zero-shot fusion, Minikel snapshot (+/- network)'),
           Patch(color=COLORS['fusion_full'], label='Zero-shot fusion, full non-clinical'),
           Patch(color=COLORS['supervised'], label='Supervised target-grouped 5-fold CV'),
           plt.Line2D([0], [0], color='#333333', ls='--', lw=1.8, label='Reference: Minikel otg_max_prod'),
           plt.Line2D([0], [0], color='#999999', ls=':', lw=1.8, label='Chance (AUROC 0.5)')]
fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.62, -0.005))
fig.suptitle('Strictly zero-shot scores (no clinical-trial labels) vs supervised target-grouped cross-validation', fontsize=27, y=0.985)
fig.tight_layout(rect=(0, 0.07, 1, 0.96))
fig.savefig(os.path.join(ROOT, 'figures', 'zero_shot_comparison.png'), dpi=300)
print('written')
