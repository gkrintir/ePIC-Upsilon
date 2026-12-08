"""Compare the full pre-detector census to the inclusive PDG branching reference.

Visit each optics separately. Use one tau pair per multinomial trial. All counts
are before detector selection. Inputs come from gen_archive.py; no ROOT access
is needed to reproduce the comparison from the published census receipts.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from .gen_decays import MODES, PAIRS, PDG, REFERENCE, _pearson


def branching(c):
    n, unresolved = c["events"], c["channel_unclassified"]
    names = [MODES[i] + MODES[j] for i, j in PAIRS]
    counts = np.array([c["channel_" + key] for key in names])
    if unresolved or n <= 1 or np.any(counts < 0) or counts.sum() != n:
        raise ValueError("expected complete exclusive pair counts for this comparison")
    # Per-event flavour vector: the two legs of a pair each carry half weight.
    basis = np.eye(3)
    pair_vector = np.array([(basis[i] + basis[j]) / 2 for i, j in PAIRS])
    frac = counts @ pair_vector / n
    deviations = pair_vector - frac
    cov = (deviations.T * counts) @ deviations / (n * (n - 1))

    def expected(p):
        return np.array([n * p[i] * p[j] * (1 if i == j else 2) for i, j in PAIRS])

    ref = expected(REFERENCE)
    fit = expected(frac)
    modes = {}
    for i, key in enumerate(MODES):
        if c["tau_minus_" + key] + c["tau_plus_" + key] != round(2 * n * frac[i]):
            raise ValueError("source charge-resolved counts disagree with unordered pair counts")
        se = math.sqrt(cov[i, i])
        unit_se = PDG.get(key, {}).get("error")
        modes[key] = dict(fraction=frac[i], event_cluster_se=se, reference=REFERENCE[i],
                          difference=frac[i] - REFERENCE[i], pdg_se=unit_se,
                          z_including_reference=(frac[i] - REFERENCE[i]) / math.hypot(se, unit_se)
                          if unit_se is not None else None)
    return dict(events=n, modes=modes, event_cluster_covariance=cov.tolist(),
                channels={name: dict(observed=int(counts[i]), fixed_pdg_expected=ref[i],
                                     fitted_independent_expected=fit[i]) for i, name in enumerate(names)},
                fixed_pdg=_pearson(counts, ref, 5), fitted_independent_flavours=_pearson(counts, fit, 3))


def compare(paths):
    results, seen = {}, set()
    for path in paths:
        data = json.loads(path.read_text())
        setting = data["sample"]
        if not data.get("all_published_runs") or data["sources_scanned"] <= 0:
            raise ValueError("incomplete source census")
        if setting in seen:
            raise ValueError("duplicated source setting")
        seen.add(setting)
        results[path.name] = branching(data["counts"])
    return dict(pdg=PDG, samples=results,
                assumptions=[
                    "One entry per generated tau pair. Each optics is examined separately.",
                    "Fixed-reference test uses central values and five degrees of freedom. It omits PDG fit uncertainty.",
                    "Fitted test uses observed single-leg flavour fractions and three degrees of freedom. It tests the factorized, charge-symmetric pair mixture.",
                    "Marginal e and mu deviations include each quoted PDG and event-cluster MC standard uncertainty in quadrature. These deviations are correlated. No PDG covariance or independent hadronic uncertainty is assumed.",
                    "Tests condition on the specified events and assume independent pairs within one setting. No tests or sample sizes are pooled across optics.",
                ])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("census", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    result = compare(args.census)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x") as output:
        json.dump(result, output, indent=2, allow_nan=False, sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    main()
