import gzip
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from analysis.scripts.background.read_epic_run import audit


def record(number, weight, mass):
    return f"""E {number} 3 8
U GEV MM
A 0 GenCrossSection {weight} 0 -1 -1
P 1 0 11 0 0 -9 9 0.000511 4
P 2 0 2212 0 0 129.9966 130 0.938 4
P 3 1 11 0 0 -7 7 0.000511 1
P 4 1 22 0 0 -2 2 0 13
V -2 0 [2,4]
P 5 -2 2212 0 0 129 129.01 0.938 1
P 6 -2 22 0 0 0 {mass} {mass} 3
P 7 6 11 1 0 0 1 0.000511 1
P 8 6 -11 -1 0 0 1 0.000511 1
"""


def sample():
    return ("HepMC::Version 3.02.05\nHepMC::Asciiv3-START_EVENT_LISTING\n"
            + record(0, 1, 8.25) + record(1, 3, 13.5)
            + r"T EPIC\|1.1.8\|DDVCS toy" + "\n"
            + "A service_name DDVCSGeneratorService\nA generated_events_number 2\n"
            + "A suprocesses_type BH\nA lepton_polarisation -1\n"
            + "A hadron_polarisation 0|0|0\nA integrated_cross_section_value 0.0123\n"
            + "A integrated_cross_section_uncertainty 0.0002\nHepMC::Asciiv3-END_EVENT_LISTING\n")


class EpICRunTest(unittest.TestCase):
    def run_audit(self, contents, compress=False):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / ("test.hepmc.gz" if compress else "test.hepmc")
            if compress:
                path.write_bytes(gzip.compress(contents.encode()))
            else:
                path.write_text(contents)
            return audit(path, "9x130", "hminus")

    def test_run_normalization_and_relative_event_weights(self):
        for compressed in [True, False]:
            result = self.run_audit(sample(), compressed)
            self.assertAlmostEqual(result["sigma_pb"], 12.3)
            self.assertAlmostEqual(result["sigma_error_pb"], .2)
            self.assertEqual((result["n_generated"], result["sumw"], result["sumw2"]), (2, 4, 10))
            self.assertEqual(result["weight_range"], [1, 3])
            self.assertEqual(result["chunk_sumw"], [4])
            self.assertEqual(result["chunk_sumw2"], [10])
            self.assertEqual(result["observed_pair_mass_range_GeV"], [8.25, 13.5])

    def test_reject_incompatible_or_incomplete_run(self):
        for before, after in [
            ("integrated_cross_section_value", "other"),
            ("A 0 GenCrossSection", "A 0 other"),
            ("lepton_polarisation -1", "lepton_polarisation 1"),
            ("suprocesses_type BH", "suprocesses_type ALL"),
            ("129.9966 130", "274.9984 275"),
            ("13.5 13.5 3", "3.4 3.4 3"),
            ("E 1 3 8", "E 0 3 8"),
            ("generated_events_number 2", "generated_events_number 100"),
            ("HepMC::Asciiv3-END_EVENT_LISTING", ""),
        ]:
            with self.subTest(before=before), self.assertRaises((ValueError, KeyError)):
                self.run_audit(sample().replace(before, after))

    def test_chunk_weights_follow_production_offsets(self):
        events = "".join(record(i, 1 if i < 1000 else 3, 10) for i in range(1001))
        contents = sample().replace(record(0, 1, 8.25) + record(1, 3, 13.5), events)
        result = self.run_audit(contents.replace("generated_events_number 2", "generated_events_number 1001"))
        self.assertEqual(result["chunk_sumw"], [1000., 3.])
        self.assertEqual(result["chunk_sumw2"], [1000., 9.])
