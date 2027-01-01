"""Check that the published pilot tables close to the saved six run records."""
import csv
import hashlib
import unittest

from extensions.ditau.pilot.bundle import HERE, NAMES, read_saved


class DitauPilotTests(unittest.TestCase):
    def test_saved_artifact_checksums(self):
        for line in (HERE / "SHA256SUMS").read_text().splitlines():
            sha, name = line.split("  ")
            self.assertEqual(hashlib.sha256((HERE / name).read_bytes()).hexdigest(), sha, name)

    def test_snapshot_identity_input_and_denominator(self):
        with (HERE / "files.csv").open() as handle:
            files = list(csv.DictReader(handle))
        self.assertEqual(len(files), 30)
        self.assertEqual(len({r["url"] for r in files}), 30)
        with (HERE / "channels.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 3 * 2 * 2 * 6)
        for name in NAMES:
            r = read_saved(HERE, name)
            inputs = [f for f in files if f["sample"] == r["sample"]]
            self.assertEqual(sum(int(f["events"]) for f in inputs), r["generated"])
            self.assertEqual(len(inputs), r["input_files"])
            self.assertEqual(len({f["generator_run"] for f in inputs}), 10)
            self.assertIsNone(r["normalization"])
            self.assertEqual(sum(x["generated"] for x in r["truth_submodes"]),r["generated"])
            self.assertTrue(any(x["tau_minus"].startswith("h") for x in r["truth_submodes"]))
            for m in r["counts"].values():
                self.assertEqual(sum(sum(x.values()) for x in m.values()), r["generated"])
            for row in rows:
                if row["sample"]+"-"+row["pid_profile"] != name:
                    continue
                v = r["channels"][row["category"]][row["channel"]]
                self.assertEqual(v["same_channel_efficiency"]["n"], int(row["correct_channel"]))
                self.assertEqual(v["same_channel_share_of_selected"]["denominator"], int(row["assigned"]))
            self.assertGreater(r["invisible_response"]["common_pt"]["all"]["tagged"]["n"], 0)
            for measure in ("tagged_pt_GeV", "pf_pt_GeV", "tagged_mass2_GeV2", "pf_mass2_GeV2"):
                avail = r["invisible_response"][measure]["response"]["availability"]
                self.assertGreater(avail["both"], 0)
                self.assertEqual(sum(avail.values()), r["generated"])
