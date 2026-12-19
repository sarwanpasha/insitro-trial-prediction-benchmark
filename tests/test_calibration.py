"""Checks for inside-fold probability calibration and out-of-fold predictions."""
import numpy as np

import fastcv as C


def test_platt_outputs_are_probabilities_and_monotone():
    rng = np.random.default_rng(0)
    s = rng.uniform(0.05, 0.95, 400)
    yy = (rng.uniform(size=400) < s).astype(int)
    p = C.Platt().fit(s, yy).predict(s)
    assert p.min() >= 0 and p.max() <= 1
    order = np.argsort(s)
    assert np.all(np.diff(p[order]) >= -1e-12) or np.all(np.diff(p[order]) <= 1e-12)


def test_isotonic_outputs_are_probabilities_and_monotone():
    rng = np.random.default_rng(1)
    s = rng.uniform(0.05, 0.95, 400)
    yy = (rng.uniform(size=400) < s).astype(int)
    p = C.Iso().fit(s, yy).predict(s)
    assert p.min() >= 0.01 - 1e-12 and p.max() <= 0.99 + 1e-12
    order = np.argsort(s)
    assert np.all(np.diff(p[order]) >= -1e-12)


def test_platt_calibration_reduces_brier_for_miscalibrated_scores():
    rng = np.random.default_rng(2)
    yy = rng.integers(0, 2, 600)
    s = np.clip(0.5 + (yy - 0.5) * 0.1 + rng.normal(0, 0.02, 600), 0.01, 0.99)  # under-confident scores
    s = np.clip((s - 0.5) * 8 + 0.5, 0.01, 0.99)  # make over-confident
    p = C.Platt().fit(s, yy).predict(s)
    assert np.mean((p - yy) ** 2) <= np.mean((s - yy) ** 2) + 1e-9


def test_fixed_score_calibration_is_fit_on_training_rows_only():
    tr, te = C.outer_splits(0, 'target')[0]
    score = C.F.otg_max_prod.values.astype(float)
    out = C.fit_predict('target', 0, 0, tr, te, ('score', score))
    expected = C.Platt().fit(score[tr], C.y[tr]).predict(score[te])
    assert np.allclose(out['platt'], expected)
    assert np.allclose(out['none'], score[te])


def test_model_predictions_are_valid_and_deterministic():
    tr, te = C.outer_splits(0, 'target')[0]
    spec = dict(features='OTG', model='lr')
    a = C.fit_predict('target', 0, 0, tr, te, spec)
    b = C.fit_predict('target', 0, 0, tr, te, spec)
    for k in ['none', 'platt', 'isotonic']:
        assert a[k].shape == (len(te),)
        assert np.all((a[k] >= 0) & (a[k] <= 1))
        assert np.allclose(a[k], b[k])


def test_model_predictions_do_not_depend_on_held_out_labels():
    tr, te = C.outer_splits(0, 'target')[2]
    spec = dict(features='ALL', model='lr', te=True)
    C._CACHE.clear()
    a = C.fit_predict('target', 0, 2, tr, te, spec)
    saved = C.y.copy()
    try:
        C.y[te] = 1 - C.y[te]
        C._CACHE.clear()
        b = C.fit_predict('target', 0, 2, tr, te, spec)
        for k in ['none', 'platt', 'isotonic']:
            assert np.allclose(a[k], b[k])
    finally:
        C.y[:] = saved
        C._CACHE.clear()
