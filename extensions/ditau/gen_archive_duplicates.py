"""Count repeated original hard configurations within each energy/optics sample.

Only aggregate counts are written. A complete sorted range search in one Gram
component avoids false negatives at rounding boundaries. Inspect two nested
levels, exclusive production and production with the two charge-ordered taus.
"""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from .gen_archive import _flat, _roles, identify

TOL_GEV2 = 1.0e-7
# k, P, k', P', V=τ−+τ+. Begin with a continuously varying scalar for the search.
PROD = [(1, 2)] + [
    ij for ij in combinations_with_replacement(range(5), 2) if ij != (1, 2)
]
# τ−,τ+ add charge ordering and decay angles to this Gram matrix.
EXTRA = [ij for ij in combinations_with_replacement(range(7), 2) if ij[1] >= 5]
COLS = [
    "particles.pid",
    "particles.status",
    "links1",
    "links2",
    "vertices.position.m_v1",
    "momentum_unit",
] + [f"particles.momentum.m_v{i}" for i in range(1, 5)]
SAMPLES = {
    "beam130": "exclusive-Upsilon1S-Ditau",
    "hiacc": "exclusive-Upsilon1S-hiacc-Ditau",
    "hidiv": "exclusive-Upsilon1S-hidiv-Ditau",
}


def gram(k, P, kp, Pp, tm, tp):
    vectors = [k, P, kp, Pp, tm + tp, tm, tp]
    columns = []
    for i, j in PROD + EXTRA:
        a, b = vectors[i], vectors[j]
        columns.append(a[:, 3] * b[:, 3] - np.einsum("ij,ij->i", a[:, :3], b[:, :3]))
    val = np.column_stack(columns)
    if not np.isfinite(val).all():
        raise ValueError("Nonfinite hard invariant")
    return val


def from_tree(t, lo, hi):
    data = t.arrays(COLS, entry_start=lo, entry_stop=hi, how=dict)
    if not ak.all(data["momentum_unit"] == 1):
        raise ValueError("Expected GeV source momenta")
    npart = ak.to_numpy(ak.num(data["particles.pid"]))
    nv = ak.to_numpy(ak.num(data["vertices.position.m_v1"]))
    ev = np.repeat(np.arange(len(npart)), npart)
    prod, end = _roles(data["links1"], data["links2"], npart, nv)
    pid, status = [_flat(data[k]) for k in COLS[:2]]
    mom = np.stack([_flat(data[k]) for k in COLS[-4:]], axis=1)

    def role(code, st, v=None):
        mask = (pid == code) & (status == st)
        if v is not None:
            mask &= prod == v[ev]
        if not np.all(np.bincount(ev[mask], minlength=len(npart)) == 1):
            raise ValueError("Missing or ambiguous hard-process role")
        return np.flatnonzero(mask)

    k, P = role(11, 4), role(2212, 4)
    if np.any(end[k] < 0) or np.any(end[P] < 0):
        raise ValueError("Missing beam vertex")
    kp, Pp = role(11, 1, end[k]), role(2212, 1, end[P])
    ups_mask = (pid == 553) & (status == 2) & (prod == end[P][ev])
    nups = np.bincount(ev[ups_mask], minlength=len(npart))
    if np.any(nups > 1):
        raise ValueError("Missing or ambiguous hard-process role")
    pair_v = end[P].copy()
    if np.any(nups == 1):
        ups = np.flatnonzero(ups_mask)
        if np.any(end[ups] < 0):
            raise ValueError("Missing Upsilon decay vertex")
        direct_tau = (np.abs(pid) == 15) & (status == 2) & (prod == end[P][ev])
        if np.any(nups[ev[direct_tau]] == 1):
            raise ValueError("Missing or ambiguous hard-process role")
        pair_v[ev[ups]] = end[ups]
    tm, tp = role(15, 2, pair_v), role(-15, 2, pair_v)
    return gram(*(mom[i] for i in [k, P, kp, Pp, tm, tp]))


def count_pairs(signatures, runs, tol=TOL_GEV2):
    """Count unordered pairs, without saving or exporting matches."""
    sig, runs = np.asarray(signatures), np.asarray(runs)
    if (
        sig.ndim != 2
        or sig.shape != (len(runs), len(PROD) + len(EXTRA))
        or not np.isfinite(sig).all()
        or not np.isfinite(tol)
        or tol < 0
    ):
        raise ValueError("Invalid signatures or absolute tolerance")
    order = np.argsort(sig[:, 0], kind="stable")
    v = sig[order, 0]
    # nextafter makes the search inclusive even if v+tol rounds downward.
    right = np.searchsorted(v, np.nextafter(v + tol, np.inf), side="right")
    remaining = right - np.arange(len(v)) - 1
    counts = {
        key: {"within_run_pairs": 0, "between_run_pairs": 0}
        for key in ["production", "production_and_tau_pair"]
    }
    for shift in range(1, int(np.max(remaining, initial=0)) + 1):
        left = np.flatnonzero(remaining >= shift)
        a, b = order[left], order[left + shift]
        diff = np.abs(sig[a] - sig[b])
        prod = np.all(diff[:, : len(PROD)] <= tol, axis=1)
        complete = prod & np.all(diff[:, len(PROD) :] <= tol, axis=1)
        same = runs[a] == runs[b]
        for name, which in [
            ("production", prod),
            ("production_and_tau_pair", complete),
        ]:
            counts[name]["within_run_pairs"] += int(np.count_nonzero(which & same))
            counts[name]["between_run_pairs"] += int(np.count_nonzero(which & ~same))
    _, size = np.unique(runs, return_counts=True)
    n = len(runs)
    within = int(np.sum(size * (size - 1) // 2))
    return {
        "runs": len(size),
        "entries": n,
        "possible_within_run_pairs": within,
        "possible_between_run_pairs": n * (n - 1) // 2 - within,
        "matches": counts,
    }


def scan(base, sample):
    files = list(Path(base).glob("*.hepmc3.tree.root"))
    found_sample, complete = identify(p.name for p in files)
    if found_sample != sample or set(complete) != {p.name for p in files}:
        raise ValueError("Expected complete pinned set of source runs for this sample")
    files.sort(key=lambda p: p.name)
    sizes = []
    for path in files:
        with uproot.open(path, array_cache=None) as f:
            sizes.append(f["hepmc3_tree"].num_entries)
    rows = np.empty((sum(sizes), len(PROD) + len(EXTRA)), dtype=np.float64)
    runs = np.repeat(np.arange(len(files), dtype=np.int16), sizes)
    start = 0
    for path, num in zip(files, sizes):
        with uproot.open(path, array_cache=None) as f:
            tree = f["hepmc3_tree"]
            for lo in range(0, num, 5000):
                hi = min(lo + 5000, num)
                rows[start + lo : start + hi] = from_tree(tree, lo, hi)
        start += num
    return count_pairs(rows, runs)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in SAMPLES:
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    results = {
        "schema": 1,
        "absolute_tolerance_GeV2": TOL_GEV2,
        "production_gram_components": len(PROD),
        "additional_tau_gram_components": len(EXTRA),
        "samples": {},
    }
    for name, sample in SAMPLES.items():
        results["samples"][sample] = scan(getattr(a, name), sample)
        print(sample, json.dumps(results["samples"][sample]), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
