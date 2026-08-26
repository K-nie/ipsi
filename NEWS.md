# ipsi 0.2.0

## Weights now use every retained principal component

`ipsi_weights()` previously took the principal component half of each trait
weight from the first component alone. It now pools contributions across every
retained component, weighting each by the share of the retained variance it
carries. Components are retained by Kaiser's rule, eigenvalue above one, which
keeps two in both maize stress environments.

The first component alone misses traits whose variation sits on a later axis. In
the maize heat stress data, leaf firing and tassel blast together carry 62.9% of
the second component under heat stress and 58.0% under combined drought and heat
stress. Under the old weighting they received 0.095 and 0.076 of the index; they
now receive 0.119 and 0.110.

* New `n_pc` argument on `ipsi_weights()` and `ipsi()`. Accepts `"kaiser"`
  (default), `"pc1"` for the 0.1.0 behaviour, or a whole number.
* `pc1_contrib` is replaced by `pc_contrib` as the working column. `pc1_contrib`
  and the new `weight_pc1` are still returned, so the old and new weights can be
  compared side by side without refitting.
* New attributes: `n_pc`, `eigen`, `pc_var`. `pc1_var` is unchanged.
* The print method reports how many components were retained and how much
  variance they explain.

### Does this change who gets selected?

Not in the maize data. Weights move by up to 0.034 and scores by up to 0.15, but
Spearman correlation between the 0.1.0 and 0.2.0 genotype scores is 1.00 in both
environments, and no genotype shifts rank. Anyone who ran 0.1.0 selected the
same lines. The change matters for how the index is interpreted, not for what it
picked here, and it may matter more in a population where the later components
carry more of the variation.

## Bundled data refreshed

`inst/extdata/hs_blups.csv` and `dshs_blups.csv` now hold the current BLUPs.
The 0.1.0 files carried earlier leaf firing and tassel blast values, correlating
0.88 and 0.999 with the current ones. Every other trait was already identical.

## Tests

Published-value tests now cover both environments and check the current Table
S14 weights. New tests cover Kaiser retention, `n_pc = "pc1"` equivalence to the
old behaviour, the sum-to-one property at every admissible `n_pc`, argument
validation, and passthrough of `n_pc` from `ipsi()`.


# ipsi 0.1.0

First release.
