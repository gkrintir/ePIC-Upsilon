import unittest

from inputs import list_bh_files as catalog


class BackgroundFileLists(unittest.TestCase):
    def test_full_lists_and_pilot_prefix(self):
        all_urls = set()
        for setting in catalog.SETTINGS:
            for helicity in catalog.HELICITIES:
                with self.subTest(setting=setting, helicity=helicity):
                    urls = catalog.file_urls(setting, helicity)
                    self.assertEqual(len(urls), 1000)
                    self.assertEqual(catalog.file_urls(setting, helicity, 4), urls[:4])
                    all_urls.update(urls)
        self.assertEqual(len(all_urls), 6000)

    def test_first_url_matches_the_snapshot_door(self):
        self.assertEqual(catalog.file_urls("9x130", "hplus", 1), [
            "root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST/ddvcs-ee-bh-1M/"
            "FILE/ab_9x130_ddvcs_ee_bhonly_hplus/plain/RECO_RNTUPLE/"
            "ab_9x130_ddvcs_ee_bhonly_hplus.0000.eicrecon.edm4eic.root",
        ])

    def test_unknown_setting_helicity_or_count(self):
        for setting, helicity, count in [
            ("9x275", "hplus", 1), ("9x130-hiacc", "hplus", 1),
            ("9x130", "both", 1), ("9x130", "hplus", 0), ("9x130", "hplus", 1001),
        ]:
            with self.subTest(setting=setting, helicity=helicity, count=count):
                with self.assertRaises(ValueError):
                    catalog.file_urls(setting, helicity, count)
