"""Regression tests for full-sample BH templates and Signal+BH figure rendering."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from analysis.scripts.background.project_bh import inspect_template, weighted_efficiency
from analysis.scripts.background.render_signal_bh_figures import (
    render_differential_summary,
    render_figure28_signal_plus_bh,
    render_two_energy_comparison,
)

REPO = Path(__file__).resolve().parents[1]
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def test_full_bh_templates_validate_all_4000_chunks():
    bh_dir = REPO / "analysis/data/bh_full"
    for setting in ("9x130", "9x275-hiacc"):
        for helicity in ("hminus", "hplus"):
            tagged = json.loads((bh_dir / f"{setting}_tagged_{helicity}.json").read_text())
            inclusive = json.loads((bh_dir / f"{setting}_inclusive_{helicity}.json").read_text())
            chunks_tag = inspect_template(tagged)
            chunks_inc = inspect_template(inclusive)
            assert len(chunks_tag) == 1000
            assert len(chunks_inc) == 1000
            assert tagged["n_generated"] == 1_000_000
            assert inclusive["n_generated"] == 1_000_000
            assert math.isclose(tagged["generated_sumw"], inclusive["generated_sumw"], rel_tol=1e-14)
            assert math.isclose(tagged["generated_sumw2"], inclusive["generated_sumw2"], rel_tol=1e-14)

            eff_tag, var_tag = weighted_efficiency(tagged, rebin=2)
            eff_inc, var_inc = weighted_efficiency(inclusive, rebin=2)
            assert eff_tag.shape == (80,)
            assert eff_inc.shape == (80,)
            assert np.all(eff_inc >= eff_tag - 1e-15)
            assert np.all(var_tag >= 0.0)
            assert np.all(var_inc >= 0.0)


def test_signal_plus_bh_figures_render_from_saved_json(tmp_path: Path):
    res_dir = REPO / "analysis/data/bh_yee_results"
    mass_data = json.loads((res_dir / "mass_fits_with_bh.json").read_text())
    diff_data = json.loads((res_dir / "differential_with_bh.json").read_text())
    two_energy_data = json.loads((res_dir / "two_energy_inclusive_bh.json").read_text())

    out1 = tmp_path / "figure28-signal-plus-bh.png"
    out2 = tmp_path / "differential-signal-plus-bh.png"
    out3 = tmp_path / "two-energy-signal-plus-bh.png"

    meta1 = render_figure28_signal_plus_bh(mass_data, diff_data, out1)
    meta2 = render_differential_summary(diff_data, out2)
    meta3 = render_two_energy_comparison(mass_data, two_energy_data, out3)

    assert meta1["layout_verified"] is True
    assert Path(meta1["output"]) == out1
    assert Path(meta2["output"]) == out2
    assert Path(meta3["output"]) == out3

    for p in (out1, out2, out3):
        assert p.is_file()
        raw = p.read_bytes()
        assert raw[:8] == PNG_MAGIC
        assert len(raw) > 25_000
