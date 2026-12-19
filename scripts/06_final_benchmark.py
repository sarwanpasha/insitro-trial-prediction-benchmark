"""Final leak-free benchmark (insitro clinical-trial success prediction).
Runs one (model, CV scheme) per process; results are merged by 07_report.py.
Usage: python scripts/06_final_benchmark.py NAME SCHEME
"""
import sys, os, time, json
sys.path.insert(0, 'scripts')
import numpy as np
import fastcv as C
TE = True
SPECS = {
 'prior': None,
 'base_score_minikel': ('score', C.F.otg_maxsim_l2g05.values),
 'base_score_l2gprod': ('score', C.F.otg_max_prod.values),
 'base_lr_OTG': dict(features='OTG', model='lr'),
 'base_hgb_OTG': dict(features='OTG', model='hgb'),
 'base_rf_OTG': dict(features='OTG', model='rf'),
 'base_lgbm_OTG': dict(features='OTG', model='lgbm'),
 'abl_hgb_OTG+OTHER': dict(features='OTG+OTHER', model='hgb'),
 'abl_hgb_OTG+OTHER+GENE': dict(features='OTG+OTHER+GENE', model='hgb'),
 'abl_hgb_OTG+OTHER+GENE+OT26': dict(features='OTG+OTHER+GENE+OT26', model='hgb'),
 'abl_hgb_NET': dict(features='NET', model='hgb'),
 'abl_hgb_ALL_noTE': dict(features='ALL', model='hgb'),
 'abl_hgb_indTE_only': dict(features='AREA', model='hgb', te=TE),
 'abl_hgb_OTG_indTE': dict(features='OTG', model='hgb', te=TE),
 'abl_rf_ALL_indTE': dict(features='ALL', model='rf', te=TE),
 'abl_lr_ALL_indTE': dict(features='ALL', model='lr', te=TE),
 'ours_hgb_ALL_indTE': dict(features='ALL', model='hgb', te=TE),
 'ours_ens_ALL_indTE': dict(features='ALL', members=['hgb', 'lgbm', 'lr'], te=TE),
 'ours_ens_ALL_noTE': dict(features='ALL', members=['hgb', 'lgbm', 'lr']),
}
name, scheme = sys.argv[1], sys.argv[2]
seeds = list(range(int(os.environ.get('NSEEDS', 5))))
t = time.time()
acc = C.run(SPECS[name], seeds, scheme)
os.makedirs('results/oof', exist_ok=True)
np.savez(f'results/oof/{scheme}__{name}.npz', **acc)
from sklearn.metrics import roc_auc_score
print(scheme, name, 'AUROC %.4f' % roc_auc_score(C.y, acc['none']), 'sec %.1f' % (time.time() - t), flush=True)
