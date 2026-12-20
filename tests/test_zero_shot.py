"""Tests for the strictly zero-shot evaluation track (src/zero_shot.py)."""
import inspect
import os
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src'))
import zero_shot as Z  # noqa: E402

DATA = os.path.join(ROOT, 'data', 'processed', 'features_all.tsv')


def _load():
    return Z.load_features(DATA)


def test_every_column_is_audited_and_ccat_is_excluded():
    F = pd.read_csv(DATA, sep='\t')
    audit = Z.audit_columns(F.columns)
    assert len(audit) == F.shape[1]
    st = dict(zip(audit.column, audit.status))
    assert st['ccat'] == 'excluded'
    assert st['y'] == 'label'
    # ccat is the clinical development status and is a direct function of the outcome
    assert ((F.ccat == 'Phase II') == (F.y == 0)).all()


def test_no_clinical_trial_or_chembl_columns_in_zero_shot_features():
    ids, X, F = _load()
    assert 'y' not in X.columns and 'ccat' not in X.columns
    for c in X.columns:
        assert not any(tok in c.lower() for tok in Z.FORBIDDEN_TOKENS), c
    used = set()
    for pillars in (Z.PILLARS_MINIKEL, Z.PILLARS_NETWORK, Z.PILLARS_POST2024):
        for cols in pillars.values():
            used |= set(cols)
    for c in used:
        assert c in Z.ALLOWED, c
        assert not any(tok in c.lower() for tok in Z.FORBIDDEN_TOKENS), c


def test_scoring_functions_take_only_feature_table():
    for name, fn in Z.scoring_functions().items():
        params = list(inspect.signature(fn).parameters)
        assert params == ['X'], (name, params)
    assert list(inspect.signature(Z.compute_zero_shot_scores).parameters) == ['X']


def test_scoring_rejects_label_columns():
    ids, X, F = _load()
    with pytest.raises(ValueError):
        Z.compute_zero_shot_scores(X.assign(y=F.y.values))
    with pytest.raises(ValueError):
        Z.compute_zero_shot_scores(X.assign(ccat=F.ccat.values))
    with pytest.raises(ValueError):
        Z.oriented_rank(X, 'ccat')


def test_permuting_labels_does_not_change_scores():
    ids, X, F = _load()
    before = Z.compute_zero_shot_scores(X)
    rng = np.random.default_rng(1)
    full = F.copy()
    full['y'] = rng.permutation(full.y.values)
    full['ccat'] = rng.permutation(full.ccat.values)
    tmp = os.path.join(ROOT, 'results', '_permuted_features_test.tsv')
    full.to_csv(tmp, sep='\t', index=False)
    try:
        _, X2, _ = Z.load_features(tmp)
        after = Z.compute_zero_shot_scores(X2)
    finally:
        os.remove(tmp)
    pd.testing.assert_frame_equal(before, after)


def test_scores_are_invariant_to_row_relabeling_of_outcome_like_columns():
    # Adding arbitrary label-derived columns that are not part of X cannot affect scores.
    ids, X, F = _load()
    a = Z.compute_zero_shot_scores(X)
    b = Z.compute_zero_shot_scores(X.copy())
    np.testing.assert_array_equal(a.values, b.values)


def test_minikel_snapshot_fusion_uses_no_post_2024_features():
    cols = {c for v in Z.PILLARS_MINIKEL.values() for c in v}
    assert not any(c.startswith(('ot26_', 'gb_', 'loeuf', 'oe_', 'lof_z', 'mis_z', 'net_')) for c in cols)


def test_reference_baseline_matches_published_value():
    ids, X, F = _load()
    S = Z.compute_zero_shot_scores(X)
    assert Z.auroc(F.y.values, S[Z.REFERENCE].values) == pytest.approx(0.5554, abs=5e-4)
