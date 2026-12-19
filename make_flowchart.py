import os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'figures', 'architecture_flowchart.png')
plt.rcParams.update({'font.family': 'DejaVu Sans'})
W, H = 24.0, 16.6
fig = plt.figure(figsize=(W, H), dpi=300)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')

C_IN = '#dce8f7'; E_IN = '#2f5d9e'
C_PRE = '#fdf0d5'; E_PRE = '#b8860b'
C_MOD = '#dceede'; E_MOD = '#2e7d4f'
C_EV = '#eadcf3'; E_EV = '#6a3d9a'
C_CV = '#f6dede'; E_CV = '#a33a3a'
LINE = '#333333'
boxes = []  # (name, rect patch)

def box(name, x, y, w, h, text, fc, ec, fs=19, weight='normal'):
    p = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=0.18', fc=fc, ec=ec, lw=2.4, mutation_aspect=1)
    ax.add_patch(p)
    t = ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fs, fontweight=weight, linespacing=1.35, color='#111111')
    boxes.append((name, (x, y, w, h), t))
    return (x, y, w, h)

def line(pts, lw=3.0):
    xs, ys = zip(*pts); ax.plot(xs, ys, color=LINE, lw=lw, solid_capstyle='butt', solid_joinstyle='miter', zorder=1)

def arrow(x1, y1, x2, y2, lw=3.0):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', color=LINE, lw=lw, mutation_scale=28, shrinkA=0, shrinkB=0), zorder=2)

ax.text(W / 2, H - 0.55, 'Leakage-free target-grouped benchmark of Phase II $\\to$ III clinical trial success prediction', ha='center', va='center', fontsize=27, fontweight='bold')

# ---- Row 1: public inputs
y1, h1 = 12.55, 2.55
inputs = [
    ('Minikel et al. 2024\ngenetic support\n(Open Targets Genetics)\n36 features', C_IN, E_IN),
    ('OMIM, Genebass and\nPICCOLO gene-trait\ngenetic evidence\n8 features', C_IN, E_IN),
    ('gnomAD constraint and\nOpen Targets target class\n/ tractability\n15 features', C_IN, E_IN),
    ('Open Targets 26.12\ngenetic associations\nby data source\n22 features', C_IN, E_IN),
    ('STRING / Reactome\nnetwork support from\nneighbouring genes\n64 features', C_IN, E_IN),
    ('Indication (MeSH ID)\nand therapeutic area\n(metabolic /\ncardiovascular)', '#eeeeee', '#555555'),
]
n = len(inputs); gap = 0.45; bw = (W - 1.2 - gap * (n - 1)) / n
in_boxes = []
for i, (txt, fc, ec) in enumerate(inputs):
    x = 0.6 + i * (bw + gap)
    in_boxes.append(box(f'in{i}', x, y1, bw, h1, txt, fc, ec, fs=17, weight='normal'))

# bus under inputs
bus_y = 11.75
cx = [b[0] + b[2] / 2 for b in in_boxes]
for c, b in zip(cx, in_boxes):
    line([(c, b[1]), (c, bus_y)])
line([(cx[0], bus_y), (cx[-1], bus_y)])

# ---- Row 2: fold-internal preprocessing
y2, h2 = 8.95, 2.05
p1 = box('prep_imp', 1.2, y2, 10.2, h2, 'Training-fold median imputation\n(medians estimated on outer-training targets only;\napplied unchanged to the held-out targets)', C_PRE, E_PRE, fs=19)
p2 = box('prep_te', 12.6, y2, 10.2, h2, 'Smoothed indication success-rate prior\n(inner out-of-fold encoding for training rows;\nfull training-fold encoding for held-out targets)', C_PRE, E_PRE, fs=19)
# from bus down to preprocessing: two arrows
for c in [p1[0] + p1[2] / 2, p2[0] + p2[2] / 2]:
    arrow(c, bus_y, c, y2 + h2)

# ---- Row 3: models
y3, h3 = 6.15, 1.95
m1 = box('model', 3.0, y3, 18.0, h3, 'Random forest (primary): 300 trees, min. 5 samples per leaf\nComparators: HistGradientBoosting, LightGBM, L2 logistic regression,\nand their probability-average ensemble',
         C_MOD, E_MOD, fs=19.5)
bus2 = 8.45
for p in [p1, p2]:
    c = p[0] + p[2] / 2
    line([(c, p[1]), (c, bus2)])
line([(p1[0] + p1[2] / 2, bus2), (p2[0] + p2[2] / 2, bus2)])
arrow(W / 2, bus2, W / 2, y3 + h3)

# ---- Row 4: calibration
y4, h4 = 3.55, 1.75
c1 = box('calib', 3.0, y4, 18.0, h4, 'Inside-fold probability calibration: Platt scaling (primary) or isotonic regression\nfit on inner target-grouped out-of-fold predictions of the outer-training fold',
         C_MOD, E_MOD, fs=19.5)
arrow(W / 2, y3, W / 2, y4 + h4)

# ---- Row 5: evaluation
y5, h5 = 0.55, 2.15
e1 = box('cv', 0.6, y5, 7.3, h5, 'Strict target-grouped 5-fold CV\n(gene target), repeated 5 times;\nout-of-fold predictions averaged\nover repeats', C_CV, E_CV, fs=19)
e2 = box('metrics', 8.35, y5, 7.3, h5, 'Out-of-fold evaluation\nAUROC, AUPRC, Brier score, ECE,\ntop-10% / top-20% precision and lift\nLeakage check: random and\nindication-grouped CV', C_EV, E_EV, fs=18.5)
e3 = box('tests', 16.1, y5, 7.3, h5, 'Paired significance tests\nDeLong test (AUROC) and\n2,000-resample paired bootstrap\nresampling targets, 95% CIs\n(no refitting in bootstrap)', C_EV, E_EV, fs=18.5)
bus3 = 2.98
line([(W / 2, y4), (W / 2, bus3)])
cs = [e[0] + e[2] / 2 for e in [e1, e2, e3]]
line([(cs[0], bus3), (cs[-1], bus3)])
for c in cs:
    arrow(c, bus3, c, y5 + h5)

# ---- automated rendered-bounds checks
fig.canvas.draw(); r = fig.canvas.get_renderer()
inv = ax.transData.inverted()
def data_extent(artist):
    bb = artist.get_window_extent(r)
    (x0, y0), (x1, y1) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
    return x0, y0, x1, y1
min_margin = 1e9; problems = []
for name, (x, y, w, h), t in boxes:
    tx0, ty0, tx1, ty1 = data_extent(t)
    m = min(tx0 - x, x + w - tx1, ty0 - y, y + h - ty1)
    min_margin = min(min_margin, m)
    print(f'{name:9s} margins L={tx0-x:.2f} R={x+w-tx1:.2f} B={ty0-y:.2f} T={y+h-ty1:.2f} in')
    if m < 0.18: problems.append(name)
# text-text overlap check across all texts
texts = list(ax.texts)
for i in range(len(texts)):
    for j in range(i + 1, len(texts)):
        a = data_extent(texts[i]); b = data_extent(texts[j])
        if a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]:
            problems.append(('overlap', texts[i].get_text()[:30], texts[j].get_text()[:30]))
# any text outside the canvas
for t in texts:
    a = data_extent(t)
    if a[0] < 0.05 or a[2] > W - 0.05 or a[1] < 0.05 or a[3] > H - 0.05: problems.append(('outside', t.get_text()[:30]))
print('min margin (in):', round(min_margin, 3), 'problems:', problems)
os.makedirs(os.path.dirname(OUT) or '.', exist_ok=True)
fig.savefig(OUT, dpi=300, facecolor='white')
