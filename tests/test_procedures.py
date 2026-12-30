import pytest

from multipletests import benjamini_hochberg, bonferroni, holm, simulate_pvalues


def test_bonferroni_by_hand():
    assert bonferroni([0.001, 0.02, 0.5], alpha=0.05) == [True, False, False]
    # the threshold is 0.05 / 4 = 0.0125, so only the first survives
    assert bonferroni([0.01, 0.02, 0.03, 0.04], alpha=0.05) == [True, False, False, False]


def test_holm_rejects_at_least_as_much_as_bonferroni():
    pvalues = [0.001, 0.008, 0.009, 0.2, 0.6]
    strict = bonferroni(pvalues, 0.05)
    stepped = holm(pvalues, 0.05)
    assert all(stepped[index] >= strict[index] for index in range(len(pvalues)))
    # step-down: 0.001 passes 0.05/3, 0.03 fails 0.05/2, and everything after it fails too
    assert holm([0.001, 0.03, 0.04], 0.05) == [True, False, False]


def test_benjamini_hochberg_by_hand():
    # 0.001 <= 1*0.05/4, 0.008 <= 2*0.05/4, 0.009 <= 3*0.05/4, 0.2 > 4*0.05/4
    assert benjamini_hochberg([0.001, 0.008, 0.009, 0.2], q=0.05) == [True, True, True, False]


def test_bh_is_monotone_in_q():
    pvalues = [0.001, 0.01, 0.04, 0.2, 0.7]
    low = sum(benjamini_hochberg(pvalues, 0.01))
    high = sum(benjamini_hochberg(pvalues, 0.2))
    assert high >= low


def test_all_null_data_rejects_few():
    pvalues, truth = simulate_pvalues(count=300, alternative_fraction=0.0, seed=1)
    rejected = benjamini_hochberg(pvalues, 0.05)
    assert sum(rejected) <= 20           # q * m at most, in expectation far fewer


def test_finds_the_alternatives():
    pvalues, truth = simulate_pvalues(count=400, alternative_fraction=0.15, effect=3.0, seed=2)
    rejected = benjamini_hochberg(pvalues, 0.1)
    true_positives = sum(1 for value, actual in zip(rejected, truth) if value and actual)
    false_positives = sum(1 for value, actual in zip(rejected, truth) if value and not actual)
    assert true_positives >= 40
    assert false_positives <= 10


def test_validation():
    with pytest.raises(ValueError):
        bonferroni([], 0.05)
    with pytest.raises(ValueError):
        bonferroni([0.1], 0.0)
    with pytest.raises(ValueError):
        bonferroni([1.5], 0.05)
    with pytest.raises(ValueError):
        holm([-0.1], 0.05)
    with pytest.raises(ValueError):
        benjamini_hochberg([0.1], 1.0)
    with pytest.raises(ValueError):
        simulate_pvalues(count=0)
    with pytest.raises(ValueError):
        simulate_pvalues(alternative_fraction=1.5)
