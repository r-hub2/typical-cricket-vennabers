# Cross Venn-Abers numerical fixtures

`cross-calibration.csv` stores aligned calibration probability/truth by case,
fold identity, and within-fold row. `cross-predictions.csv` stores each matched
fold-model probability and its expected IVAP endpoints by case/fold/new row.
`cross-combined.csv` stores the expected combined event probability by case/new
row. Decimal values retain Python's round-trip float representation: no
precision rounding is applied. The `near_knots` case stores probabilities as
hexadecimal floats so Base R also preserves adjacent values at 0.5 on R 4.1
arm64, whose decimal parser can round the predecessor onto the knot. This
changes only serialization, not the reference inputs, outputs or tolerances.

The independent oracle is Python `venn-abers` **1.5.4**, commit
`0e7b4bc575ce230134576ba1c76688d46bf99ac7`:

- Numerical module SHA-256: `ea7816e8832eef3f0fa129d2bb80dffae4efcb785f37f083fc087136edb720a5`.
- Release sdist SHA-256: `a6bf5383e618ce42d0ecb2335bba0d6b104ecbe979041f10019b57572364bc69`.
- Source: https://github.com/ip200/venn-abers/tree/0e7b4bc575ce230134576ba1c76688d46bf99ac7
- Release: https://pypi.org/project/venn-abers/1.5.4/

The generator is `tools/generate-cross-fixtures.py` in the source repository.
Run it from the repository root in the environment `cross-environment.json`
records:

```sh
uv run --no-project --python 3.14.6 --with venn-abers==1.5.4 \
  --with numpy==2.5.2 --with scipy==1.18.1 --with pandas==3.0.5 \
  --with scikit-learn==1.9.0 \
  python -I tools/generate-cross-fixtures.py <out>
```

It writes into the directory `<out>`; without that argument it overwrites the
stored files here. `cross-environment.json` preserves the actual generating
Python, platform, dependency versions, source identities, generator, fixture
hashes, seed, and explicit coverage results. The generator checks the installed
numerical module hash before using it; in the recorded environment it
reproduces every stored file byte for byte. `tools/RELEASE.md` ("Parity fixture generators (1.x)") describes the full
rerun and the review of a new reference release.
Python is optional fixture-generation tooling; normal installation and R tests
require neither Python nor networking.

The generator exercises the pinned `VennAbersCV.predict_proba` path with
classification, `precision=None`, `loss="log"`, and `cv_ensemble=True`. It
injects deterministic calibration arrays and table predictors into that
version's internal state. Thus each new-observation column is matched to its
calibration fold and the actual upstream ensemble aggregation is exercised
without training estimators or creating fresh random splits. This internal
harness is reference tooling, not a proposed public interface.

Five deterministic cases reuse the v0.2 numerical research: unequal folds
with distinct probability scales; crossed aggregate endpoints; singleton
folds; input endpoints, knots, gaps and tails; and adjacent representable
probabilities. They also cover repeated probabilities, exact test ties, and
single-class folds. The unequal case distinguishes equal-weight endpoint
aggregation from averaging fold point predictions, size weighting, and pooled
calibration using the first model's test probabilities. Its alternative
outputs are recorded in the environment asset and checked during generation.

The 100 seeded cases (`random_001` to `random_100`) use NumPy
`default_rng(20260906)`, 2–10 folds, and 25
new observations per case. Fold sizes cycle through every integer from 1 to
200; continuous/tied probabilities and mixed/single-class truth are explicit
parts of generation. Both generation and ordinary R tests verify coverage
and distinct per-model columns. These ranges are test coverage, not API caps.

Ordinary parity requires maximum absolute error at most `1e-10`, with no
relative component, for fold endpoints and combined probabilities. Tests
check schema, dimensions, ordering, double type, finiteness and range separately.
They use installed public IVAP and cross interfaces without inspecting fitted
object fields.

Many-fold stability is checked separately against exact identical-fold
reductions by invoking the production aggregation helper: `(0.9, 0.91)` at
1,024 folds gives `91/101`; `(0.4, 0.7)` at 4,096 gives `7/13`; `(0.1, 0.2)`
at 2,048 gives `2/11`. The pinned Python product merger yields respectively
1, 0.5, and 0 for these research cases. Those unstable answers are not numerical
oracles and the tolerance is not widened to accommodate them. A one-fold
internal reduction does not change the public minimum of two folds.

## Randomized IVAP fixtures

`randomized-calibration.csv` and `randomized-predictions.csv` hold the 100
Inductive cases of `test-randomized-parity.R`, separate from the Cross cases
above. Calibration sizes run from 1 to 200. Every second case draws its scores
from a small pool of tied values, two cases in ten have a single truth class,
and the others contain both. Each case has 25 new scores: 0, 1, the smallest
and largest calibration score, a point below and one above their range, and 19
uniform draws. The expected endpoints and regularized probabilities come from
the pinned `VennAbers().fit(...).predict_proba(...)` with `precision=None`.

The fixtures were generated on 2026-09-06 by a script that was never
committed. `tools/generate-randomized-fixtures.py` was rebuilt from the stored
files on 2026-12-23. With NumPy 2.4.6, the version named in their header line,
it reproduces both files byte for byte:

```sh
uv run --no-project --python 3.14.6 --with venn-abers==1.5.4 \
  --with numpy==2.4.6 --with scipy==1.18.1 --with pandas==3.0.5 \
  --with scikit-learn==1.9.0 \
  python -I tools/generate-randomized-fixtures.py <out>
```

`randomized-environment.json` records the reference identities, seed
`20260906`, the generator, both fixture hashes and the environment of that
reproducing run. The original run's Python and dependency versions other than
NumPy are not known. Stored inputs, not the seed, define parity.
