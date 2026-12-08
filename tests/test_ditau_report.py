"""Closure, visibility of absent information and sample isolation in the signal report."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from extensions.ditau.report import build_report, write_report, W_EDGES


SAMPLE = "exclusive-Upsilon1S-hiacc-Ditau"


def row(i, truth="ee", reco="ee", tag=True, matched=False, w=25.0):
    return {"file": f"root://example//{SAMPLE}/one.root", "entry": i,
            "truth": {"channel": truth, "status": "ok" if truth else "ambiguous",
                      "mass_upsilon": 9.46, "mass_tautau": 9.46, "mass_visible": 4.5 if truth else None},
            "reco": {"channel": reco, "mass_visible": 4.5 if reco else None}, "proton_tag": tag,
            "matched": matched, "kinematics": {"W": w}}


class DitauReportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.run = self.base / "run"
        self.run.mkdir()

    def save(self, events, **overrides):
        src = dict(schema_version=1, sample=SAMPLE, n_files=1, n_events=len(events))
        src.update(overrides)
        (self.run / "summary.json").write_text(json.dumps(src))
        (self.run / "events.jsonl").write_text("".join(json.dumps(e)+"\n" for e in events))

    def test_matrix_denominators_and_projection(self):
        self.save([row(0, matched=True), row(1, reco=None, w=None), row(2, reco="muh", tag=False),
                   row(3,truth=None, w=300)])
        report = build_report(self.run, lumi_fb=2.5, sigma_tautau_fb=8.0)
        self.assertEqual(report["generated"], 4)
        for matrix in report["counts"].values():
            self.assertEqual(sum(sum(line.values()) for line in matrix.values()), 4)
        sel = report["channels"]["inclusive"]["ee"]
        self.assertEqual(sel["same_channel_efficiency"]["fraction"], 1/3)
        self.assertEqual(sel["matched_same_channel_efficiency"]["fraction"], 1/3)
        self.assertEqual(sel["any_channel_efficiency"]["fraction"], 2/3)
        self.assertEqual(sel["same_channel_share_of_selected"]["fraction"], 1/2)
        self.assertEqual(report["normalization"]["projections"]["inclusive"]["ee"]["selected_reco_yield"],10)
        self.assertEqual(report["normalization"]["projections"]["inclusive"]["ee"]["correct_channel_yield"],5)
        w = report["W_GeV"]["efficiencies"]["ee"]
        self.assertEqual(w[-1]["inclusive"]["denominator"], 1)
        self.assertEqual(w[W_EDGES.index(25)+1]["inclusive"]["denominator"], 2)
        self.assertEqual(report["counts"]["proton_tagged"]["ee"]["missed"],2)
        self.assertIsNone(report["channels"]["inclusive"]["mumu"]["any_channel_efficiency"]["fraction"])

    def test_tag_and_association_unknown(self):
        self.save([row(0, tag=None, matched=None), row(1, reco=None, tag=None, matched=None)])
        report = build_report(self.run)
        self.assertIsNone(report["normalization"])
        self.assertEqual(report["counts"]["proton_tagged"]["ee"]["tag_unavailable"],1)
        tagged = report["channels"]["proton_tagged"]["ee"]["same_channel_efficiency"]
        self.assertEqual((tagged["denominator"], tagged["unknown"], tagged["fraction"]), (2, 1, None))
        # Missing tags on *unselected* events do not obscure a known inefficiency.
        self.assertEqual(report["counts"]["proton_tagged"]["ee"]["missed"], 1)
        inc = report["channels"]["inclusive"]["ee"]
        self.assertEqual(inc["same_channel_efficiency"]["fraction"], 0.5)
        self.assertIsNone(inc["matched_same_channel_efficiency"]["fraction"])
        self.assertIsNone(inc["axis_matched_share_of_known_selections"]["fraction"])

    def test_detector_response_tracks_full_phase_space_and_flow(self):
        rows = [row(0, matched=True), row(1, w=None), row(2, w=250)]
        rows[0]["detector_kinematics"] = {"W": 25, "Q2": .003, "abs_t": .15, "missing_mass2": -200}
        rows[0]["kinematics"].update({"Q2": .005, "abs_t": .16})
        rows[1]["detector_kinematics"] = {"W": 22}
        rows[2]["detector_kinematics"] = {}
        rows[1]["reco"].update({"status": "unsupported_track_pid", "channel": None, "mass_visible": None})
        self.save(rows, config={"pid_profile": "stored"})
        r = build_report(self.run)
        self.assertEqual(r["pid_profile"], "stored")
        self.assertEqual(r["reco_reason_counts"]["unsupported_track_pid"], 1)
        d = r["detector_response"]
        self.assertEqual(d["W_GeV"]["availability"],
                         {"both": 1, "truth_only": 1, "detector_only": 1, "neither": 0})
        self.assertEqual(sum(map(sum, d["abs_t_GeV2"]["counts_with_flow"])), 1)
        self.assertEqual(d["double_tag_MX2_GeV2"]["counts_with_flow"][0], 1)
        self.assertEqual(d["double_tag_MX2_GeV2"]["missing"], 2)
        self.assertEqual(sum(d["axis_matched_visible_mass_residual_GeV"]["counts_with_flow"]), 1)
        self.assertEqual(d["visible_mass_residual_GeV"]["missing"],1)

    def test_neutrino_system_preserves_coverage_and_signed_residuals(self):
        rows = [row(0), row(1, truth="muh"), row(2, truth=None)]
        rows[0]["invisible"] = dict(truth_pt=1.2, tagged_missing_pt=1.0, pf_missing_pt=2,
                                    truth_mass2=5, tagged_missing_mass2=-3)
        rows[1]["invisible"] = dict(truth_pt=2, pf_missing_pt=4, truth_mass2=15)
        rows[2]["invisible"] = dict(pf_missing_pt=1)
        self.save(rows)
        k = build_report(self.run)["invisible_response"]
        self.assertEqual(k["tagged_mass2_GeV2"]["response"]["availability"]["both"], 1)
        by = k["pf_pt_GeV"]["by_true_channel"]
        self.assertEqual((by["muh"]["generated"],by["muh"]["reco_available"]), (1,1))
        self.assertEqual(by["unresolved"]["residual"]["missing"], 1)
        h = k["tagged_mass2_GeV2"]["residual"]
        from bisect import bisect_right
        self.assertEqual(h["counts_with_flow"][bisect_right(h["edges"], -8)], 1)
        self.assertEqual(h["missing"], 2)
        self.assertEqual(k["common_pt"]["all"]["tagged"]["n"], 1)
        self.assertAlmostEqual(k["common_pt"]["all"]["tagged"]["mean_residual_GeV"], -.2)
        self.assertAlmostEqual(k["common_pt"]["all"]["pf"]["mean_absolute_residual_GeV"], .8)

    def test_signed_submode_pairs_close_on_generated_and_tagged(self):
        rows = [row(0, truth="eh", reco="eh", tag=True), row(1, truth="eh", reco="ee", tag=None)]
        for e in rows:
            e["truth"].update(tau_minus={"mode":"h","prongs":3,"submode":"h3p1pi0"},
                              tau_plus={"mode":"e","prongs":1,"submode":"e"})
        self.save(rows)
        sub, = build_report(self.run)["truth_submodes"]
        self.assertEqual((sub["tau_minus"],sub["tau_plus"],sub["generated"]), ("h3p1pi0","e",2))
        self.assertEqual((sub["assigned_any"],sub["assigned_correct_channel"],sub["tagged_any"]), (2,1,1))
        self.assertEqual((sub["tag_unavailable_any"],sub["tag_unavailable_correct_channel"]), (1,0))

    def test_invalid_or_mixed_stream_refused(self):
        self.save([row(0), row(0)])
        with self.assertRaisesRegex(ValueError, "repeated"):
            build_report(self.run)
        other = row(1)
        other["file"] = "root://other//exclusive-Upsilon1S-hidiv-Ditau/test.root"
        self.save([row(0), other], n_files=2)
        with self.assertRaisesRegex(ValueError, "cannot combine"):
            build_report(self.run)
        self.save([row(0)], n_events=3)
        with self.assertRaisesRegex(ValueError, "event count"):
            build_report(self.run)
        with self.assertRaisesRegex(ValueError, "supply both"):
            build_report(self.run, lumi_fb=2.5)

    def test_figures_and_header_only_channels(self):
        self.save([row(0)])
        dest = self.base / "report"
        write_report(self.run, dest)
        for name in ("migration.png", "visible_mass.png", "efficiency_w.png", "kinematics.png", "invisible.png", "report.md", "channel_efficiencies.csv", "report.json"):
            self.assertGreater((dest / name).stat().st_size, 64)
        with self.assertRaises(FileExistsError):
            write_report(self.run, dest)
