import unittest
from unittest.mock import patch

from extensions.ditau import samples, variations


def candidates(ch, mass, **alternatives):
    baseline = dict(channel=ch, mass_visible=mass)
    return {v: alternatives.get(v, baseline) for v in variations.CONFIGS}


class PairedCuts(unittest.TestCase):
    def test_same_net_count_can_hide_a_migration(self):
        p = variations.PairedCounts()
        p.update("hh", candidates("hh", 2., track_pt_0p25=dict(channel=None, mass_visible=None)))
        p.update("muh", candidates(None, None, track_pt_0p25=dict(channel="hh", mass_visible=3.)))
        p.update(None, candidates("hh", 2., photon_dressed=dict(channel="hh", mass_visible=2.2)))
        self.assertEqual((p.n, p.unresolved), (3, 1))
        rows = {(r["variation"], r["channel"]): r for r in p.results()}
        r = rows["track_pt_0p25", "hh"]
        self.assertEqual((r["generated"], r["assigned"], r["correct_channel"]), (1, 2, 0))
        self.assertEqual((r["assigned_gain"], r["assigned_loss"], r["delta_assigned"]), (1, 1, 0))
        self.assertEqual(r["delta_correct_channel"], -1)
        self.assertEqual(rows["photon_dressed", "hh"]["mass_changed_in_common"], 1)
        self.assertEqual(rows["baseline","hh"]["assigned_gain"], 0)
        for name in variations.CONFIGS:
            self.assertEqual(sum(r["generated"] for (v, _), r in rows.items() if v == name), 2)
        with self.assertRaises(ValueError):
            p.update("ee", {"baseline": dict(channel="ee")})

    def test_rejects_foreign_optics_before_read(self):
        good = samples.select("exclusive-Upsilon1S-Ditau", limit=1)
        wrong = samples.select("exclusive-Upsilon1S-hidiv-Ditau", limit=1)
        with patch.object(variations.reader, "iter_events") as read:
            with self.assertRaises(ValueError):
                variations.study(dict(good, files=wrong["files"]))
        read.assert_not_called()
