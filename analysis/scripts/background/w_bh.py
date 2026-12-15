"""Conditional BH yields and shared-denominator MC covariance in reconstructed W bins."""
import json
from pathlib import Path

import numpy as np

from .project_bh import BENCHMARK, MASS_EDGES, inspect_template

W_EDGES = np.array([20., 50., 55., 60., 65., 100.])


def ratio_covariance(sumw, sumw2, total, total_w2, cross_sumw2=None):
    """Covariance of disjoint weighted-bin fractions with a common generated denominator.

    Each event contributes w*(p_surv*I_bin - r_bin) / total to the influence vector.
    Unselected events contribute -w*r_bin/total. Flattening is W-major.
    """
    p = np.asarray(sumw, dtype=float).ravel() / total
    q = np.asarray(sumw2, dtype=float).ravel()
    qc = q if cross_sumw2 is None else np.asarray(cross_sumw2, dtype=float).ravel()
    cross = np.outer(qc, p)
    cov = (np.diag(q) - cross - cross.T + total_w2 * np.outer(p, p)) / total**2
    np.fill_diagonal(cov, np.maximum(0.0, np.diag(cov)))
    return cov


def moments(chunks, shape, window=False):
    histograms = [c["w_mass"] for c in chunks]
    if window:
        histograms = [h["one_s_window"] for h in histograms]
    arrays = {}
    for key in ("counts", "sumw", "sumw2"):
        cells = np.asarray([h[key] for h in histograms])
        if (cells.shape != (len(chunks), *shape) or not np.all(np.isfinite(cells))
                or np.any(cells < 0) or (key == "counts" and cells.dtype.kind not in "ui")):
            raise ValueError(f"invalid {key} in W template")
        arrays[key] = cells.sum(axis=0)
    return arrays


def project_benchmark(paths, luminosity=2.5, chunk_parity=None, bootstrap_draws=0, rng=None):
    """Project equal helicity exposure; parity 0/1 uses its own independent MC denominator."""
    if not np.isfinite(luminosity) or luminosity <= 0 or chunk_parity not in (None, 0, 1):
        raise ValueError("positive luminosity and chunk parity None, 0 or 1 required")
    if (not isinstance(bootstrap_draws, (int, np.integer)) or bootstrap_draws < 0
            or (bootstrap_draws and rng is None)):
        raise ValueError("bootstrap count must be a nonnegative integer; supply an RNG to sample")
    benchmark = json.loads(BENCHMARK.read_text())
    if (benchmark["status"], benchmark["process"], benchmark["unit"]) != (
            "conditional-generator-benchmark", "ep_elastic_bh_ee", "pb"):
        raise ValueError("unrecognized BH generator benchmark")
    templates = [json.loads(Path(p).read_text()) for p in paths]
    if len(templates) != 2 or {t["helicity"] for t in templates} != {"hplus", "hminus"}:
        raise ValueError("one W template per helicity required")
    edges = MASS_EDGES[::2]
    results = []
    for shape in ((len(W_EDGES) - 1, len(edges) - 1), (len(W_EDGES) - 1,)):
        size = int(np.prod(shape))
        results.append(dict(expected=np.zeros(shape), mc_covariance=np.zeros((size, size)),
                            integration_shifts={}, components={}, raw_counts={}))
    if bootstrap_draws:
        for result in results:
            result["bootstrap_expected"] = np.zeros((bootstrap_draws, *result["expected"].shape))
    # Stable RNG order also when the caller reverses the two input paths.
    for t in sorted(templates, key=lambda t: t["helicity"]):
        by_id = inspect_template(t)
        h = t["helicity"]
        grid = t["w_mass"]
        window = grid["one_s_window"]
        if ((t["setting"], t["selection"]) != ("9x275-hiacc", "proton-tagged")
                or not np.array_equal(grid["w_edges_GeV"], W_EDGES)
                or not np.allclose(grid["mass_edges_GeV"], edges, rtol=0, atol=1e-10)
                or not np.isclose(window["mass_center_GeV"], 9.46030, rtol=0, atol=1e-10)
                or not np.isclose(window["mass_halfwidth_GeV"], 0.159, rtol=0, atol=1e-10)):
            raise ValueError("template has incompatible beam, cuts or binning")
        for scalar, binned in (("counts", "counts"), ("sumw_bins", "sumw"), ("sumw2_bins", "sumw2")):
            if not np.allclose(np.sum(grid[binned], axis=0), np.reshape(t[scalar], (-1, 2)).sum(axis=1),
                               rtol=1e-10, atol=1e-10):
                raise ValueError("W projection disagrees with the standard mass histogram")
        all_chunks = list(by_id.values())
        chunks = [by_id[i] for i in sorted(by_id) if chunk_parity is None or i % 2 == chunk_parity]
        if not chunks:
            raise ValueError("empty chunk parity subset")
        for c in all_chunks:
            gen, gen2 = c["generated_sumw"], c["generated_sumw2"]
            if (not np.all(np.isfinite([gen, gen2])) or min(gen, gen2) <= 0
                    or gen**2 > c["n_generated"] * gen2 * (1 + 1e-10)):
                raise ValueError("invalid generated TFoam moments")
        total = sum(c["generated_sumw"] for c in chunks)
        total_w2 = sum(c["generated_sumw2"] for c in chunks)
        if bootstrap_draws:
            # Resample whole files independently in each helicity. Numerators,
            # common generated denominator and exact mass window share each draw.
            n = len(chunks)
            repeats = rng.multinomial(n, np.full(n, 1/n), size=bootstrap_draws)
            draw_denominator = repeats @ np.array([c["generated_sumw"] for c in chunks])
        rate = benchmark["samples"]["9x275"][h]
        if (not np.all(np.isfinite([rate["cross_section_pb"], rate["integration_uncertainty_pb"]]))
                or rate["cross_section_pb"] <= 0 or rate["integration_uncertainty_pb"] < 0):
            raise ValueError("invalid conditional generator benchmark")
        exposure = 500. * luminosity  # pb^-1 for this helicity
        scale = exposure * rate["cross_section_pb"]
        for is_window, result in zip((False, True), results):
            source = window if is_window else grid
            shape = result["expected"].shape
            complete = moments(all_chunks, shape, is_window)
            if not all(np.allclose(x, source[key], rtol=1e-10, atol=1e-10) for key, x in complete.items()):
                raise ValueError("sum over chunks disagrees with inclusive W template")
            subset = complete if chunk_parity is None else moments(chunks, shape, is_window)
            q, q2 = subset["sumw"], subset["sumw2"]
            if (q.sum() > total * (1 + 1e-10) or q2.sum() > total_w2 * (1 + 1e-10)
                    or np.any(q**2 > (1 + 1e-10) * subset["counts"] * q2)):
                raise ValueError("selected moments exceed generated moments or fail weight consistency")
            fraction = q / total
            result["components"][h] = scale * fraction
            result["expected"] += scale * fraction
            result["mc_covariance"] += scale**2 * ratio_covariance(q, q2, total, total_w2)
            if bootstrap_draws:
                hist = [c["w_mass"]["one_s_window"] if is_window else c["w_mass"] for c in chunks]
                selected = np.asarray([a["sumw"] for a in hist]).reshape(len(chunks), -1)
                draws = scale * (repeats @ selected) / draw_denominator[:, None]
                result["bootstrap_expected"] += draws.reshape(bootstrap_draws, *shape)
            result["raw_counts"][h] = subset["counts"]
            result["integration_shifts"][h] = exposure * rate["integration_uncertainty_pb"] * fraction
    mass, window = results
    mass.update(one_s_window=window, w_edges_GeV=W_EDGES.copy(), mass_edges_GeV=edges.copy())
    return mass
