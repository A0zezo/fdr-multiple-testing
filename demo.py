"""Bonferroni, Holm and Benjamini-Hochberg on simulated tests with a known truth."""
from multipletests import benjamini_hochberg, bonferroni, holm, simulate_pvalues

print(f"  {'scenario':<28} {'method':<12} {'rejected':>9} {'true pos':>9} {'false pos':>10} {'FDP':>6}")
for label, kwargs in (
    ("all nulls, 300 tests", {"count": 300, "alternative_fraction": 0.0, "effect": 3.0, "seed": 1}),
    ("10 percent real, 300 tests", {"count": 300, "alternative_fraction": 0.1, "effect": 2.5, "seed": 2}),
    ("10 percent real, weak effect", {"count": 300, "alternative_fraction": 0.1, "effect": 1.0, "seed": 3}),
):
    pvalues, truth = simulate_pvalues(**kwargs)
    for name, method, level in (("bonferroni", bonferroni, 0.05), ("holm", holm, 0.05), ("benjamini-hochberg", benjamini_hochberg, 0.1)):
        rejected = method(pvalues, level)
        true_positives = sum(1 for value, actual in zip(rejected, truth) if value and actual)
        false_positives = sum(1 for value, actual in zip(rejected, truth) if value and not actual)
        total = true_positives + false_positives
        fdp = false_positives / total if total else 0.0
        print(f"  {label:<28} {name:<19} {sum(rejected):>9} {true_positives:>9} {false_positives:>10} {fdp:>6.2f}")
    print()
