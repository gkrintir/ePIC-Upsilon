"""Detector-only visible-pair selection, independent of any generator record."""
import json
import math
import unittest

from extensions.ditau.reco import RecoConfig, reconstruct


def particle(pdg, q, phi=0., eta=0., pt=1.0, **extra):
    return dict(pdg=pdg, charge=q, px=pt*math.cos(phi), py=pt*math.sin(phi),
                pz=pt*math.sinh(eta), **extra)


class VisibleDitau(unittest.TestCase):
    def test_channels_and_charge_conjugates(self):
        for a, b, channel in ((11, 11, "ee"), (11, 13, "emu"), (13, 13, "mumu"),
                              (11, 211, "eh"), (13, 321, "muh"), (321, 211, "hh")):
            for x, y in ((a, b), (b, a)):
                with self.subTest(x=x, y=y):
                    # Only |PDG| is a PID hypothesis; EDM charge gives leg sign.
                    out = reconstruct([particle(x, -1), particle(y, 1, math.pi)])
                    self.assertEqual(out["status"], "selected")
                    self.assertEqual(out["channel"], channel)
                    self.assertEqual([z["charge"] for z in out["legs"]], [-1, 1])
                    self.assertGreater(out["mass_visible"], 2.0)
                    json.dumps(out, allow_nan=False)

    def test_known_visible_mass(self):
        pair = [particle(11, 1), particle(11, -1, math.pi)]
        self.assertAlmostEqual(reconstruct(pair)["mass_visible"],
                               2*math.hypot(1, .000510999), places=10)

    def test_unknown_or_unsupported_is_not_substituted(self):
        for pdg in (0, 2212):
            out = reconstruct([particle(pdg, 1), particle(11, -1, math.pi)])
            self.assertEqual(out["status"], "unsupported_track_pid")
            self.assertIsNone(out["channel"])

    def test_opposite_net_charge_and_no_extra_tracks(self):
        self.assertEqual(reconstruct([particle(13, 1), particle(11, 1, math.pi)])["status"],
                         "unbalanced_charge")
        event = [particle(211, 1), particle(211, -1, 2), particle(11, -1)]
        self.assertEqual(reconstruct(event)["status"], "unbalanced_charge")

    def test_fiducial_and_malformed_inputs(self):
        event = [particle(211, -1), particle(211, 1, 3)]
        for extra in [particle(0, 1, pt=0.1), particle(11, 1, eta=4.0)]:
            self.assertEqual(reconstruct(event+[extra])["channel"], "hh")
        for extra in [particle(11, 1, pt=math.nan), {}, particle(211, 0), particle(11.2, 1)]:
            self.assertEqual(reconstruct(event+[extra])["status"], "invalid_charged_input")
        with self.assertRaises(ValueError):
            RecoConfig(hadronic_prongs=())

    def test_remnant_treatment(self):
        pair = [particle(211, 1), particle(11, -1, math.pi)]
        third = particle(11, -1, eta=-2.5)
        fourth = particle(2212, 1, eta=3.0)
        out = reconstruct(pair+[third, fourth])
        self.assertEqual(out["channel"], "eh")
        self.assertEqual(out["diagnostics"]["scattered_electron_index"], 2)
        self.assertEqual(out["diagnostics"]["forward_proton_indices"], [3])
        self.assertEqual({k for x in out["legs"] for k in x["track_indices"]}, {0, 1})
        self.assertIsNone(reconstruct(pair+[third], config={"allow_scattered_electron": False})["channel"])
        self.assertEqual(reconstruct(pair+[fourth]*2)["status"], "multiple_forward_protons")
        # An identified tagger particle is never eligible even if its PID is 0.
        out = reconstruct(pair+[particle(0, -1, is_tagger_electron=True)])
        self.assertEqual(out["channel"], "eh")
        self.assertEqual(out["diagnostics"]["tagger_electron_indices"], [2])

    def test_ambiguous_choice_of_scattered_electron(self):
        event = [particle(211, 1), particle(11, -1, 1, -2.3), particle(11, -1, 3, -2.4)]
        self.assertEqual(reconstruct(event)["status"], "ambiguous_partition")

    def test_unordered_disjoint_three_and_five_prong_legs(self):
        for n in (3, 5):
            hadrons = [particle(211, -1 if i%2 == 0 else 1,
                                (-1)**i*(math.pi-.03), pt=.4) for i in range(n)]
            tracks = [particle(11, 1)] + hadrons
            res = reconstruct(tracks)
            self.assertEqual(res["channel"], "eh")
            self.assertEqual(res["legs"][0]["prongs"], n)
            self.assertEqual(res["legs"][0]["track_indices"], list(range(1, n+1)))
            self.assertEqual(reconstruct(tracks[::-1])["mass_visible"], res["mass_visible"])
            self.assertIsNone(reconstruct(tracks, config={"hadronic_prongs": (1,)})["channel"])
        hadrons[0] = particle(211, -1, 1.0, pt=.4)
        self.assertIsNone(reconstruct([particle(11,1)]+hadrons)["channel"])

    def test_nearby_legs_and_large_multiplicity(self):
        self.assertEqual(reconstruct([particle(11, -1), particle(13, 1, .1)])["status"],
                         "no_valid_partition")
        self.assertEqual(reconstruct([particle(211, 1)]*12)["status"], "too_many_tracks")

    def test_only_unmatched_photon_hypotheses_dress_hadronic_leg_once(self):
        tracks = [particle(13, 1, phi=0.), particle(211, -1, phi=math.pi-.05)]
        neutrals = [particle(22, 0, -math.pi+.05, pt=.35), particle(22, 0, .05),
                    particle(130, 0, math.pi-.04), particle(22, 0, math.pi, pt=.05)]
        undressed = reconstruct(tracks, neutrals)
        dressed = reconstruct(tracks, neutrals, RecoConfig(dress_photons=True))
        self.assertEqual(dressed["legs"][0]["photon_indices"], [0])
        self.assertEqual(dressed["legs"][1]["photon_indices"], [])
        self.assertGreater(dressed["mass_visible"], undressed["mass_visible"])
        self.assertEqual(undressed["legs"][0]["photon_indices"], [])

    def test_invalid_photon_inputs_and_reproducible_configuration(self):
        cfg = RecoConfig(dress_photons=True)
        pair = [particle(211, 1), particle(211, -1, 3)]
        self.assertEqual(reconstruct(pair, [{}], cfg)["status"], "invalid_neutral_input")
        self.assertEqual(reconstruct(pair, [], cfg),
                         reconstruct(pair, [], json.loads(json.dumps(cfg.to_dict()))))
