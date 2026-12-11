"""Check mass windows, catalogue identity, and per-W-bin conditional BH projection."""
import json
from pathlib import Path

import numpy as np
import pytest

from analysis.scripts.background.project_bh import BENCHMARK, inspect_template, weighted_efficiency
from analysis.scripts.background.w_bh import W_EDGES, project_benchmark, ratio_covariance
from production.bh_template import ONE_S_MASS, w_mass_moments


DATA = Path(__file__).resolve().parents[1] / "analysis/data/bh_pilot"


def test_exact_window_and_histogram_edges():
    mass = np.array([8., 12., ONE_S_MASS - .1589, ONE_S_MASS + .1591])
    w = np.array([20., 100., 65., 64.9])
    weight = np.array([1., 2., 3., 4.])
    grid = w_mass_moments(mass, w, weight, W_EDGES)
    counts = np.asarray(grid["counts"])
    assert counts.shape == (5, 80)
    assert counts[0, 0] == counts[-1, -1] == 1
    assert counts.sum() == len(weight)
    narrow = grid["one_s_window"]
    np.testing.assert_array_equal(narrow["counts"], [0, 0, 0, 0, 1])
    np.testing.assert_array_equal(narrow["sumw"], [0, 0, 0, 0, 3])
    np.testing.assert_array_equal(narrow["sumw2"], [0, 0, 0, 0, 9])


def test_covariance_matches_event_influence_vectors():
    weight = np.array([1., 3., 2., 5.])
    selected = np.array([[1, 0], [0, 1], [1, 0], [0, 0]])
    totals = weight @ selected
    influence = weight[:, None] * (selected - totals / weight.sum()) / weight.sum()
    actual = ratio_covariance(totals, (weight**2) @ selected, weight.sum(), weight @ weight)
    np.testing.assert_allclose(actual, influence.T @ influence, atol=1e-15)


@pytest.mark.parametrize("prefix,start", [("w", 0), ("w_validation", 20)])
def test_saved_template_reduces_to_inclusive_projection(prefix, start):
    paths = [DATA / f"{prefix}_9x275-hiacc_{h}.json" for h in ("hminus", "hplus")]
    sample = project_benchmark(paths)
    result = sample["expected"].sum(axis=0)
    expected = np.zeros_like(result)
    inclusive_variance = 0.
    for p in paths:
        t = json.loads(p.read_text())
        assert sorted(inspect_template(t)) == list(range(start, start + 20))
        fractions, _ = weighted_efficiency(t, rebin=2)
        total = sum(t["sumw_bins"])
        total2 = sum(t["sumw2_bins"])
        scale = 1250 * json.loads(BENCHMARK.read_text())["samples"]["9x275"][t["helicity"]]["cross_section_pb"]
        expected += scale * fractions
        inclusive_variance += scale**2 * ratio_covariance([total], [total2], t["generated_sumw"], t["generated_sumw2"])[0, 0]
        assert all(c["file"] == Path(c["file"]).name for c in t["chunks"])
    np.testing.assert_allclose(result, expected, atol=1e-10)
    np.testing.assert_allclose(sample["mc_covariance"].sum(), inclusive_variance)
    if start == 0:
        for p in paths:
            new, original = (json.loads(q.read_text()) for q in (p, p.with_name(p.name.removeprefix("w_"))))
            for field in ("n_generated", "generated_sumw", "counts", "sumw_bins", "sumw2_bins"):
                np.testing.assert_allclose(new[field], original[field], atol=1e-10)


def test_rejects_external_path_reusing_catalogue_basename():
    t = json.loads((DATA / "9x275-hiacc_hminus.json").read_text())
    basename = Path(t["chunks"][0]["file"]).name
    t["chunks"][0]["file"] = "https://unrelated.example/" + basename
    with pytest.raises(ValueError, match="unexpected"):
        inspect_template(t)
