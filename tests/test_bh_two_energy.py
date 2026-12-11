"""Unit tests for inclusive 10 fb^-1 two-energy Signal + BH kinematic histograms."""
from __future__ import annotations

import numpy as np

from analysis.scripts.background.two_energy_bh import _bh_inclusive_weights, _hist_1d, panel_specs


def test_bh_inclusive_weights_and_projective_histogram():
    stream_m = {
        "generated_sumw": 500.0,
        "generated_sumw2": 600.0,
        "n_generated": 500,
        "foam_weight": np.array([1.0, 2.0]),
        "reco_mass": np.array([9.46, 11.5]),
        "reco_W": np.array([45.0, 85.0]),
        "sigma_epz": np.array([18.0, 18.0]),
        "reco_pT": np.array([0.4, 0.6]),
        "reco_y": np.array([0.5, 1.2]),
        "reco_t_proj": np.array([0.16, 0.36]),
        "proj_scale": np.array([2.5, 0.0]),
    }
    stream_p = dict(stream_m)
    rates = {
        "hminus": {"cross_section_pb": 10.0, "integration_uncertainty_pb": 0.5},
        "hplus": {"cross_section_pb": 20.0, "integration_uncertainty_pb": 1.0},
    }

    # At 9x130 (W in [20, 70]), only entry 0 passes selected_8_12
    m130 = _bh_inclusive_weights({"hminus": stream_m, "hplus": stream_p}, rates, "9x130", 10.0, 1.0)
    # Exposure per helicity = 5000 pb^-1; weight_0 = 5000 * (10 + 20) * (1.0 / 500) = 300.0
    assert np.isclose(m130["scaled_weight"][m130["selected_8_12"]].sum(), 300.0)

    # At 9x275 (W in [20, 100]), both entries pass selected_8_12 -> 300 + 600 = 900.0
    m275 = _bh_inclusive_weights({"hminus": stream_m, "hplus": stream_p}, rates, "9x275", 10.0, 1.0)
    assert np.isclose(m275["scaled_weight"][m275["selected_8_12"]].sum(), 900.0)

    # Projective |t| uses scaled_weight_proj = scaled_weight * proj_scale and density=True
    edges = np.array([0.0, 0.25, 0.50])
    h_proj, _ = _hist_1d(m275, m275["selected_8_12"], "reco_t_proj", edges, projective=True, density=True)
    # Entry 0 has t_proj=0.16 (bin 0, width 0.25), scaled_weight_proj = 300 * 2.5 = 750 -> density = 3000.0
    # Entry 1 has proj_scale=0.0 -> excluded from projective histogram
    assert np.allclose(h_proj, [3000.0, 0.0])

    specs = panel_specs()
    assert set(specs) == {"quarkonium", "decay", "scattered", "estimators"}
