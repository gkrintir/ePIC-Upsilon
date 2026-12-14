import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from analysis.scripts.background import project_bh as bh


def template(h):
    # Two overweight events of weight 2 in adjacent 25-MeV bins, plus 998 misses.
    n = len(bh.MASS_EDGES) - 1
    return dict(setting="9x275-hiacc", selection="proton-tagged", helicity=h,
                sample=bh.sample_name("9x275-hiacc", h), n_generated=1000,
                w_range_GeV=[20., 100.], sigma_epz_range_GeV=[16.2, 19.8],
                mass_edges_GeV=bh.MASS_EDGES.tolist(), counts=[1, 1] + [0] * (n - 2),
                sumw_bins=[2, 2] + [0] * (n - 2), sumw2_bins=[4, 4] + [0] * (n - 2),
                generated_sumw=1002., generated_sumw2=1006.,
                chunks=[dict(file=bh.file_urls("9x275-hiacc", h)[0], n_generated=1000,
                             generated_sumw=1002., generated_sumw2=1006.)])


def audit(h, sigma):
    return dict(energy="9x275", helicity=h, generator="EpIC", generator_version="1.1.8",
                subprocess="BH", n_generated=1_000_000, chunk_size=1000,
                chunk_sumw=[1002.] * 1000, chunk_sumw2=[1006.] * 1000,
                sigma_pb=sigma, sigma_error_pb=sigma / 10, source_sha256="1" * 64,
                observed_pair_mass_range_GeV=[8.00001, 13.99999])


class ProjectionTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.paths = [self.write(h, template(h)) for h in ("hminus", "hplus")]
        self.runs = [self.write(h + "-run", audit(h, s))
                     for h, s in (("hminus", 6.), ("hplus", 9.))]

    def write(self, name, data):
        path = self.dir / (name + ".json")
        path.write_text(json.dumps(data))
        return path

    def test_source_cross_sections_with_weighted_acceptance(self):
        p = bh.project(self.paths, self.runs, 2.5, figure28=True)
        self.assertEqual(p["mode"], "production-run normalization")
        self.assertAlmostEqual(sum(p["bh_expected"]), 2500 * 7.5 * 4 / 1002)
        self.assertAlmostEqual(p["figure28"]["bh_expected"][0], sum(p["bh_expected"]))
        self.assertAlmostEqual(sum(p["figure28"]["1S"]), 91.5581356363798)
        _, v = bh.weighted_efficiency(template("hminus"), rebin=2)
        self.assertAlmostEqual(p["figure28"]["bh_template_mc_error"][0],
                               1250 * np.sqrt((6**2 + 9**2) * v[0]))

    def test_unknown_rate_has_only_conditional_shapes_and_fractions(self):
        p = bh.project(self.paths, figure28=True)
        self.assertNotIn("bh_expected", p)
        self.assertAlmostEqual(sum(p["components"]["hminus"]["selected_fraction"]), 4/1002)
        self.assertAlmostEqual(sum(p["figure28"]["bh_shapes"]["hplus"]), 1)
        with self.assertRaises(ValueError):
            bh.project(self.paths, luminosity=2.5)
        with self.assertRaises(ValueError):
            bh.project([self.paths[0], self.paths[0]])

    def test_reject_mismatched_run_and_file_list(self):
        r = audit("hplus", 9.)
        r["chunk_sumw"][0] += 1
        self.write("hplus-run", r)
        with self.assertRaisesRegex(ValueError, "chunk weights"):
            bh.project(self.paths, self.runs, 2.5)
        t = template("hminus")
        t["chunks"][0]["file"] = bh.file_urls("9x275-hidiv", "hminus")[0]
        self.write("hminus", t)
        with self.assertRaisesRegex(ValueError, "detector chunk"):
            bh.project(self.paths)

    def test_deterministic_fractional_survival_ratio_variance(self):
        t = template("hminus")
        # Event 0 has w=2, p=0.5 (wp=1, w^2 p^2=1, w^2 p=2); Event 1 has w=2, p=0.25 (wp=0.5, w^2 p^2=0.25, w^2 p=1)
        n = len(bh.MASS_EDGES) - 1
        t["sumw_bins"] = [1.0, 0.5] + [0.0] * (n - 2)
        t["sumw2_bins"] = [1.0, 0.25] + [0.0] * (n - 2)
        t["sumw2_cross_bins"] = [2.0, 1.0] + [0.0] * (n - 2)
        eff, var = bh.weighted_efficiency(t, rebin=2)
        r = 1.5 / 1002.0
        expected_var = (1.25 - 2.0 * r * 3.0 + (r**2) * 1006.0) / (1002.0**2)
        self.assertAlmostEqual(eff[0], r)
        self.assertAlmostEqual(var[0], expected_var, places=14)
