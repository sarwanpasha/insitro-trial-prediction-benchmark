"""Checks that the cross-validation protocol is leakage-free."""
import numpy as np
import pytest

import fastcv as C


def test_cohort_shape():
    assert len(C.F) == 918
    assert int(C.y.sum()) == 443
    assert C.F.gene.nunique() == 402


@pytest.mark.parametrize('seed', [0, 1, 2])
def test_target_grouped_folds_are_target_disjoint(seed):
    folds = C.outer_splits(seed, 'target')
    assert len(folds) == 5
    seen = np.zeros(len(C.F), int)
    for tr, te in folds:
        assert set(C.F.gene.values[tr]).isdisjoint(set(C.F.gene.values[te]))
        assert set(tr).isdisjoint(set(te))
        seen[te] += 1
        assert C.y[te].min() == 0 and C.y[te].max() == 1
    assert (seen == 1).all()  # every pair is held out exactly once


def test_indication_grouped_folds_are_indication_disjoint():
    for tr, te in C.outer_splits(0, 'indication'):
        assert set(C.IND[tr]).isdisjoint(set(C.IND[te]))


def test_random_folds_partition_rows():
    seen = np.zeros(len(C.F), int)
    for tr, te in C.outer_splits(0, 'random'):
        seen[te] += 1
    assert (seen == 1).all()


def _encoding_from_rows(rows):
    enc, mu = C.te_fit(C.IND[rows], C.y[rows], C.M_TE)
    return enc, mu


def test_indication_prior_uses_training_fold_only():
    tr, te = C.outer_splits(0, 'target')[0]
    C._CACHE.clear()
    fp = C.fold_prep('target', 0, 0, tr)
    enc_train, mu_train = _encoding_from_rows(tr)
    assert fp['enc'] == enc_train
    assert fp['mu'] == pytest.approx(mu_train)
    assert fp['mu'] == pytest.approx(C.y[tr].mean())
    # encoding equals the smoothed training-fold success rate of each indication
    for ind, val in enc_train.items():
        m = C.IND[tr] == ind
        expected = (C.y[tr][m].sum() + C.M_TE * C.y[tr].mean()) / (m.sum() + C.M_TE)
        assert val == pytest.approx(expected)


def test_indication_prior_ignores_held_out_labels():
    tr, te = C.outer_splits(0, 'target')[0]
    C._CACHE.clear()
    before = C.fold_prep('target', 0, 0, tr)
    enc_before = dict(before['enc']); inner_before = before['inner_te'].copy()
    saved = C.y.copy()
    try:
        C.y[te] = 1 - C.y[te]  # flip every held-out label
        C._CACHE.clear()
        after = C.fold_prep('target', 0, 0, tr)
        assert after['enc'] == enc_before
        assert np.array_equal(after['inner_te'], inner_before)
    finally:
        C.y[:] = saved
        C._CACHE.clear()


def test_inner_oof_encoding_does_not_use_own_label():
    # For a training row, the inner encoding must be computable without that row's own label:
    # flipping one training label may change other rows' encodings but the check below verifies the
    # inner encoding of each row is computed from an inner-training partition that excludes it.
    tr, te = C.outer_splits(0, 'target')[1]
    inner = C.splits(tr, C.y[tr], 0 + 100, 'target')
    covered = np.zeros(len(tr), int)
    for itr, iva in inner:
        assert set(itr).isdisjoint(set(iva))
        covered[iva] += 1
        assert set(C.F.gene.values[tr][itr]).isdisjoint(set(C.F.gene.values[tr][iva]))
    assert (covered == 1).all()


def test_unseen_indication_falls_back_to_training_mean():
    enc, mu = C.te_fit(np.array(['a', 'a', 'b']), np.array([1, 0, 1]), 5)
    out = C.te_apply(enc, np.array(['zzz']), mu)
    assert out[0] == pytest.approx(mu)


def test_imputation_uses_training_medians_only():
    Xtr = np.array([[1.0, np.nan], [3.0, 10.0], [5.0, 20.0]])
    Xte = np.array([[np.nan, np.nan], [100.0, 1000.0]])
    A, B = C._impute(Xtr.copy(), Xte.copy())
    assert A[0, 1] == 15.0
    assert B[0, 0] == 3.0 and B[0, 1] == 15.0
    assert not np.isnan(A).any() and not np.isnan(B).any()
