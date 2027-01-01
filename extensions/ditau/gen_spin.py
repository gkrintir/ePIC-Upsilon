"""Longitudinal pion polarimeter for original, afterburned Υ → ττ HepMC3 events.

Angles use two distinct helicity axes. Each axis is the flight direction of
its own tau in the tau-pair rest frame. No detector inputs or spin tags enter.
"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from .gen_archive import _flat, _roles, identify


def dot(a, b):
    return a[:, 3] * b[:, 3] - np.einsum("ij,ij->i", a[:, :3], b[:, :3])


def helicity_cos(pion, tau, pair):
    """Return cosθ via invariant products, equivalent to two rotationless boosts.

    In the tau rest frame the parent's pair 3-momentum points *opposite* its
    helicity axis. The sign below includes that reversal. Both charges use the
    same definition, without an extra CP sign on the positive pion.
    """
    mt2 = dot(tau, tau)
    if np.any(mt2 <= 0):
        raise ValueError("non-timelike tau")
    m = np.sqrt(mt2)
    epi, epair = dot(pion, tau) / m, dot(pair, tau) / m
    a, b = epi**2 - dot(pion, pion), epair**2 - dot(pair, pair)
    if np.any(a <= 0) or np.any(b <= 0):
        raise ValueError("undefined polarimeter or helicity axis")
    c = (dot(pion, pair) - epi * epair) / np.sqrt(a * b)
    if not np.all(np.isfinite(c)) or np.any(abs(c) > 1 + 1.0e-7):
        raise ValueError("unphysical polarimeter angle")
    return np.clip(c, -1.0, 1.0)


def select(data):
    """Strict, charge-conjugate direct πν decays at two distinct decay vertices."""
    counts = ak.to_numpy(ak.num(data["pid"]))
    nv = ak.to_numpy(ak.num(data["vertex"]))
    prod, end = _roles(data["links1"], data["links2"], counts, nv)
    ev = np.repeat(np.arange(len(counts)), counts)
    total_v = int(nv.sum())
    pdg, status = _flat(data["pid"]), _flat(data["status"])
    p4 = np.stack([_flat(data[f"p{i}"]) for i in range(1, 5)], axis=1)
    if not np.all(np.isfinite(p4)):
        raise ValueError("nonfinite source four-vector")

    # Rows can be shuffled within any source event; look up daughters by vertex ID.
    if total_v == 0 or not len(pdg):
        return np.empty((0, 2)), np.empty(0)
    vertex_out = np.bincount(prod[prod >= 0], minlength=total_v)
    vertex_in = np.bincount(end[end >= 0], minlength=total_v)
    tau_indices, pi_indices, valid = [], [], np.ones(len(counts), dtype=bool)
    for sign in (1, -1):  # PDG 15 is tau minus
        tau = (pdg == 15 * sign) & (status == 2)
        is_unique = np.bincount(ev[tau], minlength=len(counts)) == 1
        ti = np.zeros(len(counts), dtype=int)
        ti[ev[tau]] = np.flatnonzero(tau)
        v = end[ti]
        safe = np.maximum(0, v)
        is_pion = (pdg == -sign * 211) & (status == 1) & (prod >= 0)
        is_nu = (pdg == sign * 16) & (status == 1) & (prod >= 0)
        npion = np.bincount(prod[is_pion], minlength=total_v)
        nnu = np.bincount(prod[is_nu], minlength=total_v)
        pi_by_v = np.zeros(total_v, dtype=int)
        pi_by_v[prod[is_pion]] = np.flatnonzero(is_pion)
        valid &= (
            is_unique
            & (v >= 0)
            & (vertex_in[safe] == 1)
            & (vertex_out[safe] == 2)
            & (npion[safe] == 1)
            & (nnu[safe] == 1)
            & (prod[ti] >= 0)
        )
        tau_indices.append(ti)
        pi_indices.append(pi_by_v[safe])
    a, b = tau_indices
    valid &= (prod[a] == prod[b]) & (end[a] != end[b])
    ta, tb = p4[a[valid]], p4[b[valid]]
    pair = ta + tb
    angles = np.stack(
        [
            helicity_cos(p4[pi[valid]], t, pair)
            for pi, t in zip(pi_indices, (ta, tb), strict=True)
        ],
        axis=1,
    )
    # Pure point-vector Born reference, angle integrated. Use pair mass event by event.
    mass_term = 2 * (dot(ta, ta) + dot(tb, tb)) / dot(pair, pair)
    vector_mean_product = (2 - mass_term) / (2 + mass_term) / 9
    return angles, vector_mean_product


def scan(path):
    path = Path(path)
    sample, _ = identify([path.name])
    fields = {
        "pid": "particles/particles.pid",
        "status": "particles/particles.status",
        "vertex": "vertices/vertices.position.m_v1",
        "links1": "links1",
        "links2": "links2",
        "momentum_unit": "momentum_unit",
    }
    fields.update(
        {f"p{i}": f"particles/particles.momentum.m_v{i}" for i in range(1, 5)}
    )
    arrays, refs = [], []
    with uproot.open(path) as f:
        tree = f["hepmc3_tree"]
        total = tree.num_entries
        for start in range(0, total, 10000):
            data = {
                k: tree["hepmc3_event/" + name].array(
                    entry_start=start, entry_stop=start + 10000
                )
                for k, name in fields.items()
            }
            if not np.all(np.asarray(data["momentum_unit"]) == 1):
                raise ValueError("expected source momenta in GeV")
            angles, vec = select(data)
            arrays.append(angles)
            refs.append(vec)
    if not arrays:
        raise ValueError("empty original source file")
    angles = np.concatenate(arrays)
    receipt = dict(events=total, selected=len(angles))
    return sample, receipt, angles, np.concatenate(refs)


def _measurement(mean, influences):
    n = len(influences)
    return dict(
        value=float(mean),
        se=float(np.std(influences, ddof=1) / math.sqrt(n)) if n > 1 else None,
    )


def summarize(groups, references):
    """One row per generated event. Optics settings are never combined."""
    a = np.concatenate(groups)
    if len(a) < 3:
        raise ValueError("fewer than three selected pion pairs")
    x, y = a.T
    mx, my = x.mean(), y.mean()
    dx, dy = x - mx, y - my
    vx, vy = np.mean(dx**2), np.mean(dy**2)
    if min(vx, vy) <= 0:
        raise ValueError("constant angular marginal")
    product = x * y
    cov = np.mean(dx * dy)
    rho = cov / math.sqrt(vx * vy)
    # Conditional permutation null pairs permuted y with x *within* each file.
    # Per-file E[mean(x y)] and Var[mean(x y)] under a uniform random permutation
    # are mx*my and vx*vy/(n−1) with population central moments, respectively.
    n = len(a)
    null = var = 0.0
    for g in groups:
        if len(g) < 1:
            continue
        gx, gy = g.T
        null += len(g) / n * gx.mean() * gy.mean()
        if len(g) > 1:
            var += (len(g) / n) ** 2 * gx.var() * gy.var() / (len(g) - 1)
    null_se = math.sqrt(var)
    # One pion per signed leg. Neither direction has acceptance cuts.
    hist, edges, _ = np.histogram2d(x, y, bins=12, range=((-1, 1), (-1, 1)))
    ref = np.concatenate(references)
    if len(ref) != n:
        raise ValueError("reference and selected-event lengths differ")
    return dict(
        selected=n,
        cos_minus=_measurement(mx, x),
        cos_plus=_measurement(my, y),
        mean_product=_measurement(product.mean(), product),
        covariance=_measurement(cov, dx * dy),
        correlation=_measurement(
            rho, dx * dy / math.sqrt(vx * vy) - rho / 2 * (dx**2 / vx + dy**2 / vy)
        ),
        factorized=dict(
            expected_mean_product=float(null),
            random_pairing_sd=null_se,
            z=float((product.mean() - null) / null_se) if null_se > 0 else None,
            method="analytic permutation within each original run file",
        ),
        born_vector_mean_product=float(ref.mean()),
        edges=edges.tolist(),
        counts=hist.astype(int).tolist(),
    )


def render_spin(samples, path):
    """Plot residuals against pooled marginals per setting for visual inspection."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    residuals = {}
    for name, sample in samples.items():
        h = np.asarray(sample["counts"], dtype=float)
        ref = np.outer(h.sum(axis=1), h.sum(axis=0)) / h.sum()
        residuals[name] = np.divide(
            h - ref, np.sqrt(ref), out=np.zeros_like(h), where=ref > 0
        )
    limit = max(1.0, max(np.max(abs(v)) for v in residuals.values()))
    fig, ax = plt.subplots(
        1,
        len(samples),
        figsize=(4.4 * len(samples) + 1, 4.5),
        squeeze=False,
        layout="constrained",
    )
    titles = {
        "exclusive-Upsilon1S-Ditau": "9×130",
        "exclusive-Upsilon1S-hiacc-Ditau": "9×275 high acceptance",
        "exclusive-Upsilon1S-hidiv-Ditau": "9×275 high divergence",
    }
    for a, (name, grid) in zip(ax.flat, residuals.items(), strict=True):
        s = samples[name]
        im = a.pcolormesh(
            s["edges"],
            s["edges"],
            grid.T,
            shading="flat",
            cmap="RdBu_r",
            norm=TwoSlopeNorm(vcenter=0, vmin=-limit, vmax=limit),
        )
        a.set(
            aspect="equal",
            xlabel="cos θ−",
            ylabel="cos θ+",
            title=titles.get(name, name),
        )
        a.set_xticks([-1, -0.5, 0, 0.5, 1])
        a.set_yticks([-1, -0.5, 0, 0.5, 1])
    fig.colorbar(
        im,
        ax=list(ax.flat),
        shrink=0.68,
        label="(pairs − factorized expectation) / √expectation",
    )
    fig.suptitle("Pion directions in direct τ− → π− ν and τ+ → π+ ν̄ decays")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=135)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sources", nargs="+", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--plot", type=Path, help="also save the angle correlation plot")
    opt = p.parse_args(argv)
    if len({f.name for f in opt.sources}) != len(opt.sources) or opt.jobs < 1:
        p.error("pass unique original generator basenames and a positive job count")
    by_sample = defaultdict(list)
    out = {}
    with ProcessPoolExecutor(max_workers=opt.jobs) as pool:
        for s, receipt, angles, ref in pool.map(scan, sorted(opt.sources)):
            by_sample[s].append((receipt, angles, ref))
    for s, rows in sorted(by_sample.items()):
        files, groups, refs = zip(*rows, strict=True)
        for f, g in zip(files, groups, strict=True):
            if len(g):
                product = g[:, 0] * g[:, 1]
                f["mean_product"] = _measurement(product.mean(), product)
                f["cos_minus"] = _measurement(g[:, 0].mean(), g[:, 0])
                f["cos_plus"] = _measurement(g[:, 1].mean(), g[:, 1])
        out[s] = dict(
            events=sum(f["events"] for f in files),
            # Sequence only by aggregate count. No source address, hash or run ID is published.
            runs=sorted(
                files,
                key=lambda f: (
                    f["selected"],
                    f.get("mean_product", {}).get("value", 0),
                ),
            ),
            **summarize(groups, refs),
        )
    opt.out.parent.mkdir(parents=True, exist_ok=True)
    opt.out.write_text(
        json.dumps(dict(schema_version=1, samples=out), indent=2, allow_nan=False)
        + "\n"
    )
    if opt.plot:
        render_spin(out, opt.plot)
    return out


if __name__ == "__main__":
    main()
