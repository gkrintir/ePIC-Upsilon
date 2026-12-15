import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from analysis.scripts.background.plot_bh_comparison import render


class BHComparisonPlotTest(unittest.TestCase):
    def test_renders_binned_projection_and_rejects_shape_only(self):
        edges = np.linspace(8, 12, 81)
        states = {s: .1 * np.sin(np.arange(80) / 80 * np.pi) for s in ("1S", "2S", "3S")}
        bg = np.ones(80)
        result = dict(mode="conditional generator benchmark", selection="proton-tagged",
                      setting="9x275-hiacc", luminosity_fb_inv=2.5,
                      components={h: dict(n_generated=1000, raw_counts=[1] * 160)
                                  for h in ("hplus", "hminus")},
                      figure28=dict(mass_edges_GeV=edges, bh_expected=bg, bh_template_mc_error=bg / 8,
                                    signal_plus_bh_expected=bg + sum(states.values()), **states))
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) / "comparison.png"
            render(result, dest)
            self.assertTrue(dest.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            result["mode"] = "per-helicity weighted acceptance"
            with self.assertRaisesRegex(ValueError, "luminosity-normalized"):
                render(result, dest)
