"""Run separately with scikit-learn==1.7.2; no Python needed by R tests."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
import sklearn
from scipy.special import logit
from sklearn.calibration import _SigmoidCalibration

assert sklearn.__version__ == "1.7.2"
root = Path(__file__).resolve().parent
cases = {
    "ordinary": ([.01, .12, .3, .4, .6, .7, .83, .99], [0, 0, 1, 0, 1, 0, 1, 1]),
    "rare": (np.linspace(.01, .99, 40), [0] * 39 + [1]),
    "constant": ([.6] * 8, [0] * 6 + [1] * 2),
    "two": ([.2, .8], [0, 1]),
    "saturated": ([0, 0, .1, .2, .8, .9, 1, 1], [0, 1, 0, 0, 1, 1, 0, 1]),
    # Many L-BFGS-B iterations: the optimizer path, not only its tolerances, matters.
    "concentrated": (.5 + .01 * np.sin(np.arange(1, 31)), [0, 1, 0, 0, 1, 1] * 5),
}
rows = []
logit_rows = []


def add_logit_rows(name, x, y, new):
    """`probability_logit`: the calibrator on clipped logits; stores probabilities."""
    eps = np.finfo(float).eps
    p_logit, new_logit = (logit(np.clip(v, eps, 1 - eps)) for v in (x, new))
    model = _SigmoidCalibration().fit(p_logit, y)
    for role, values, scores in [("P", x, p_logit), ("prediction", new, new_logit)]:
        for i, (value, prediction) in enumerate(zip(values, model.predict(scores))):
            logit_rows.append([name, role, value, y[i] if role == "P" else "", prediction])


for input_type in ["probability", "glm_link"]:
    for name, (x, y) in cases.items():
        x = np.array(x, dtype=float)
        if input_type == "glm_link":
            x = (x - .5) * (1e150 if name == "saturated" else 100)
        model = _SigmoidCalibration().fit(x, y)
        for role, values in [("P", x), ("prediction", np.linspace(min(x), max(x), 11))]:
            for i, (value, prediction) in enumerate(zip(values, model.predict(values))):
                rows.append([input_type, name, role, value, y[i] if role == "P" else "", prediction])
        if input_type == "probability":
            add_logit_rows(name, x, y, np.linspace(min(x), max(x), 11))
with (root / "sigmoid-reference.csv").open("w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["input", "case", "role", "score", "truth", "probability"])
    w.writerows(rows)
with (root / "sigmoid-line-search.csv").open() as f:
    line_search = list(csv.DictReader(f))
add_logit_rows("line_search", np.array([float(r["score"]) for r in line_search]),
               [int(r["truth"]) for r in line_search], np.linspace(0, 1, 11))
# Not named sigmoid-*: sigmoid-environment.json stays the record of the other two.
with (root / "probability-logit-reference.csv").open("w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["case", "role", "base_probability", "truth", "probability"])
    w.writerows(logit_rows)

environment = {
    "sklearn": sklearn.__version__, "numpy": np.__version__, "scipy": scipy.__version__,
    "source": "https://github.com/scikit-learn/scikit-learn/blob/1.7.2/sklearn/calibration.py",
    # The commit that tag 1.7.2 points to.
    "commit": "25dee604bae18205b01548348388baf7a1cdfe0e",
    "generator": "tests/testthat/extdata/generate-sigmoid-reference.py", "absolute_tolerance": 1e-7,
}
(root / "sigmoid-environment.json").write_text(json.dumps({
    **environment,
    "fixture_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in sorted(root.glob("sigmoid-*.csv"))},
    "fixture_origin": {
        "sigmoid-reference.csv": "Written by the generator named in this record.",
        "sigmoid-line-search.csv": (
            "Not written by any generator and cannot be regenerated. Captured on 2026-09-30 "
            "(commit 06f9227) from a 200-row pairwise Sigmoid P set of the v0.9 tuning "
            "acceptance on which L-BFGS-B ends in ABNORMAL_TERMINATION_IN_LNSRCH at the "
            "optimum; the capture script was not kept. Its hash pins the stored file."),
    },
}, indent=2) + "\n")
fixture = root / "probability-logit-reference.csv"
(root / "probability-logit-environment.json").write_text(json.dumps({
    **environment,
    "fixture_sha256": {fixture.name: hashlib.sha256(fixture.read_bytes()).hexdigest()},
    "transformation": "logit(clip(base_probability, eps, 1 - eps)) before _SigmoidCalibration, eps = 2**-52",
}, indent=2) + "\n")
