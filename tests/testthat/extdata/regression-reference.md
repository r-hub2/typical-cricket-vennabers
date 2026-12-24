# Inductive regression reference evidence

Source: [Python venn-abers 1.5.4](https://github.com/ip200/venn-abers/tree/0e7b4bc575ce230134576ba1c76688d46bf99ac7),
commit `0e7b4bc575ce230134576ba1c76688d46bf99ac7`, source module SHA-256
`ea7816e8832eef3f0fa129d2bb80dffae4efcb785f37f083fc087136edb720a5`.
The [agreed regression contract](https://github.com/RMKruse/vennabers/issues/5#issuecomment-5561777290)
defines the R interface and numerical exceptions.

`tools/generate-regression-fixtures.py` in the source repository verifies the
source checkout commit, version and module hash. Run it from the repository
root with a checkout of the reference at that commit (tag `v1_5_4`) on
`PYTHONPATH` and the dependency versions in `regression-environment.json`:

```sh
git clone https://github.com/ip200/venn-abers <checkout>
git -C <checkout> checkout 0e7b4bc575ce230134576ba1c76688d46bf99ac7
PYTHONPATH=<checkout>/src \
  uv run --no-project --python 3.14.6 --with numpy==2.5.3 \
    --with scipy==1.18.1 --with pandas==3.0.5 --with scikit-learn==1.9.0 \
    python tools/generate-regression-fixtures.py <out>
```

The environment JSON records actual versions, seed, options, coverage, the
generator and SHA-256 hashes of every CSV. In the recorded environment the
generator reproduces every stored file byte for byte. `tools/RELEASE.md` ("Parity fixture generators (1.x)") describes the full
rerun and the review of a new reference release.
Normal installed-package tests need neither Python nor a network connection.

The 116 cases comprise five deterministic and 24 seeded random cases, each in
four target transformations: ordinary (`s=1`), small (`s=1e-12`), large
(`s=1e120`) and shifted (`s=1`, additive shift `1e5`). Here `s` is the positive
unit scale fixed before generation, not estimated from errors. Every comparison
uses `abs(actual-expected) <= 1e-10*s + 1e-10*abs(expected)`. Separate checks
cover shape, double types, finiteness, ordering and positional identity.

The options CSV stores requested and effective moderation, unit scale and outer
bounds. The calibration CSV stores actual truth/prediction pairs and the two
moderated target vectors produced by upstream `VennAbersCV.fit`. An identity
estimator supplies exact predictions; a nonshuffled split places the actual
calibration rows last, after three unused proper-training rows. This harness
exercises model-backed Python components; it does not imply a public manual
Python regression wrapper API or package-managed R model training.

## Valid components and retained defects

`VennAbersCV.predict_interval` supplies direct endpoints and Formula 6 points.
Its upper regression endpoint is valid. Its lower scan has defects, including
an incorrect lower endpoint outside the calibration score range, tie handling,
and dependence on equal-score row ordering. Instead, the lower reference is
the negated **upper** regression component on negated predictions and negated
lower-moderated truths. Reflection exchanges isotonic lower and upper insertion
problems. All ordinary-scale endpoints are additionally checked against the
independent max-min characterization of isotonic regression in R, with the
hypothetical observation explicitly appended and equal scores pooled.

For example, truth `(-10,0,2,6,20)`, all scores zero, `m=1`, and new score `-1`
give moderated lower truth `(-10,0,2,6,6)` and `a=-10`. The correct lower
endpoint is `-10`; the direct Python lower endpoint is `-1`. The valid upper
endpoint is `8`. At the tied score zero, lower `-1` and upper `8` merge to
`29/7`; these values are independently hand-checked in the R contract tests.

The predictions CSV preserves direct Python points and both direct bounds,
including nonfinite outputs. `direct_valid` identifies all three direct outputs
agreeing with the component result within the fixed tolerance. There are 1,099
valid rows, compared directly in R, and 337 defective rows retained visibly.
Every row, including the latter, is compared against the valid component
endpoints and their Formula 6 merger. These counts are asserted in tests.
This is component parity with explicit defect repairs, not blanket wrapper parity.

When both merger weights `L-a` and `b-U` vanish, upstream Formula 6
(`venn_abers.py`, `VennAbersCV.predict_interval`) computes 0/0 without a guard.
NumPy then returns NaN rather than raising. The reference's endpoints carry
roundoff, though, so its weights are often a few ulps instead of exactly zero.
The merger is then finite but arbitrary: the endpoint whose weight survived,
or a roundoff-weighted mix when both did. The stored fixture shows all three.
In the 24 rows where R's weights vanish exactly (constant truth and the
`zero_weights_*` cases), the direct Python point is NaN in 14 rows, where the
reference's own endpoints are exact. In 6 rows it is the one endpoint that
roundoff moved, for example `7.0000000000000036e+120` in `constant_large`. In 4
`constant_small` rows it is a mix. None of these is a usable value. R detects
the exact case (`scale > 0` in `.regression_point`) and returns the midpoint of
the bounds under the agreed contract; `test-regression-parity.R` pins these
counts and the midpoint.
Constant truth, nonconstant zero weights, very small positive weights,
coincident bounds, extreme finite values, epsilon rounding/domain errors and
fresh-process RDS restoration have separate public contract tests. Reference
NaNs are never treated as desired predictions. Independent hand calculations
also check maximum moderation (`m=2` on five tied scores: lower 1, upper 4,
point 3) and numeric 0/1 regression outcomes.

## Fixture maintenance: near-zero single weights

Before regenerating or extending these fixtures, check rows where one merger
weight is exactly zero and the other is tiny compared with the unit scale. In
such rows the reference's Formula 6 point follows the roundoff in its
endpoints, not the exact value. Randomized differential testing
([#146](https://github.com/RMKruse/vennabers/issues/146)) found 448 IVAR and
334 CVAR rows that differ from the reference because both weights vanish
exactly. It also found one near miss: one weight exactly zero, weight ratio
2.8e-5, `k=3`, R exact by rational arithmetic, with the reference's roundoff
at 0.62 of the comparison tolerance. A fixture of that shape could therefore
fail although R is right. Check a failing row of this shape with exact rational
arithmetic before treating it as an R defect; the tolerance is not widened for
reference roundoff. Rows with both weights exactly zero are a separate case:
there the reference returns NaN, an endpoint or a roundoff mix, and R the
midpoint (see above).
