"""Three multiple-testing procedures: Bonferroni, Holm and Benjamini-Hochberg.

Bonferroni divides alpha by the number of tests, which controls the chance of even one false positive and
costs a lot of power. Holm is a step-down version of the same idea and is uniformly at least as powerful.
Benjamini-Hochberg controls the false discovery *rate* instead: sort the p-values, find the largest k with
p(k) <= k * q / m, and reject everything up to k. That is the right target when you are screening many
candidates and can tolerate a known fraction of them being wrong.
"""
from __future__ import annotations

import random


def _check(pvalues, level):
    values = [float(value) for value in pvalues]
    if not values:
        raise ValueError("no p-values")
    if any(value < 0 or value > 1 for value in values):
        raise ValueError("p-values must be between 0 and 1")
    if not 0 < level < 1:
        raise ValueError("the level must be between 0 and 1")
    return values


def bonferroni(pvalues, alpha: float = 0.05):
    values = _check(pvalues, alpha)
    threshold = alpha / len(values)
    return [value <= threshold for value in values]


def holm(pvalues, alpha: float = 0.05):
    values = _check(pvalues, alpha)
    count = len(values)
    order = sorted(range(count), key=lambda index: values[index])
    rejected = [False] * count
    for position, index in enumerate(order):
        threshold = alpha / (count - position)
        if values[index] <= threshold:
            rejected[index] = True
        else:
            break
    return rejected


def benjamini_hochberg(pvalues, q: float = 0.05):
    values = _check(pvalues, q)
    count = len(values)
    order = sorted(range(count), key=lambda index: values[index])
    cutoff = -1
    for position, index in enumerate(order, start=1):
        if values[index] <= position * q / count:
            cutoff = position
    rejected = [False] * count
    for position in range(cutoff):
        rejected[order[position]] = True
    return rejected


def simulate_pvalues(count: int = 200, alternative_fraction: float = 0.1, effect: float = 2.0, seed: int = 0):
    """p-values from a one-sided z-test: nulls are uniform, alternatives are shifted by `effect`."""
    if count < 1:
        raise ValueError("count must be at least 1")
    if not 0 <= alternative_fraction <= 1:
        raise ValueError("alternative_fraction must be in [0, 1]")
    rng = random.Random(seed)
    import math
    values = []
    truth = []
    for index in range(count):
        is_alternative = rng.random() < alternative_fraction
        shift = effect if is_alternative else 0.0
        statistic = rng.gauss(shift, 1.0)
        values.append(0.5 * math.erfc(statistic / math.sqrt(2)))
        truth.append(is_alternative)
    return values, truth
