# fdr-multiple-testing

Bonferroni, Holm and Benjamini-Hochberg on the same p-values. Bonferroni divides alpha by the number of
tests, which controls the chance of even one false positive and costs power. Holm is a step-down version of
the same idea, uniformly at least as powerful. Benjamini-Hochberg controls the false discovery *rate*
instead: sort the p-values, find the largest k with `p(k) <= k * q / m`, and reject everything up to k,
which is the right target when you are screening many candidates and can tolerate a known fraction of them
being wrong.

## Layout

```
multipletests/procedures.py   bonferroni, holm, benjamini_hochberg, simulate_pvalues
tests/test_procedures.py      hand-computed examples, step-down behaviour, monotonicity, FDP checks, errors
demo.py                       three scenarios with a known truth, all three procedures
```

## Run it

```
python3 -m pytest -q
python3 demo.py
```

## Real output

```
  scenario                     method        rejected  true pos  false pos    FDP
  all nulls, 300 tests         bonferroni                  0         0          0   0.00
  all nulls, 300 tests         holm                        0         0          0   0.00
  all nulls, 300 tests         benjamini-hochberg          0         0          0   0.00

  10 percent real, 300 tests   bonferroni                  7         7          0   0.00
  10 percent real, 300 tests   holm                        7         7          0   0.00
  10 percent real, 300 tests   benjamini-hochberg         18        17          1   0.06

  10 percent real, weak effect bonferroni                  0         0          0   0.00
  10 percent real, weak effect holm                        0         0          0   0.00
  10 percent real, weak effect benjamini-hochberg          0         0          0   0.00
```

Tests:

```
.......                                                                  [100%]
7 passed in 0.01s
```

## What the numbers say

- With 10 percent real effects and a strong signal, Bonferroni and Holm each reject 7 tests, all of them
  true, while Benjamini-Hochberg at q=0.1 rejects 18: 17 true and 1 false, a false discovery proportion of
  0.06. That is the trade the method is for, and it is below the 0.1 it promises.
- Under the global null, all three reject nothing. That is the property that matters most and the easiest
  one to break with an off-by-one in the sorted loop.
- With a weak effect, all three reject nothing: 300 tests at effect 1.0 is below the power of any of them at
  these levels, which is an honest zero rather than a claim.
- The hand-computed tests pin the arithmetic: with four p-values `[0.001, 0.008, 0.009, 0.2]` at q=0.05, BH
  rejects the first three because 0.009 <= 3 * 0.05 / 4.

## Limits

- BH's guarantee assumes independence or positive dependence (PRDS) among the tests. Under arbitrary
  dependence the rate can exceed q, and the Benjamini-Yekutieli correction would be needed.
- No Storey q-values, no local false discovery rates, no empirical-null estimation. This is the original
  1995 procedure.
- The p-values are assumed valid. Nothing here checks the test behind them, and a mis-specified test makes
  every correction meaningless.
- No effect sizes or confidence intervals alongside the decisions, so a rejection does not tell you how
  large the effect is.
- Two of my hand-computed expectations in the tests were wrong at first (Bonferroni's threshold with four
  tests, and Holm's step-down stopping rule). Both are corrected and commented, and the demo output is what
  settled them.
