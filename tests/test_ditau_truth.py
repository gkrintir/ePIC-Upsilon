"""Signal ancestry, weak-decay labels and fiducial truth kinematics."""
import json
import math
import unittest

from extensions.ditau.truth import CHANNELS, classify, kinematics


def part(pdg, status, parents=(), px=0., py=0., pz=0., mass=0.):
    return dict(pdg=pdg, status=status, parents=list(parents),
                px=px, py=py, pz=pz, mass=mass)


def add_decay(ev, tau, mode):
    sign = 1 if ev[tau]["pdg"] == 15 else -1
    flavor = {"e": (11, -12, 16), "mu": (13, -14, 16), "h": (-211, 16)}[mode]
    for daughter in flavor:
        ev.append(part(sign*daughter, 1, [tau], px=sign*1., mass=0.14 if mode == "h" and daughter == -211 else 0.))


def explicit(a="e", b="h"):
    ev = [part(553, 2, mass=9.46),
          part(15, 2, [0], pz=4., mass=1.776), part(-15, 2, [0], pz=-4., mass=1.776)]
    add_decay(ev, 1, a)
    add_decay(ev, 2, b)
    return ev


def implicit():
    ev = [part(11, 4, pz=-9., mass=0.000511),
          part(22, 13, [0], pz=-2., mass=-0.1), part(11, 1, [0], pz=-7., mass=0.000511),
          part(2212, 4, pz=130., mass=0.938), part(2212, 1, [1, 3], pz=120., mass=0.938),
          part(15, 2, [1, 3], pz=4., mass=1.776), part(-15, 2, [3, 1], pz=-4., mass=1.776)]
    add_decay(ev, 5, "mu")
    add_decay(ev, 6, "h")
    return ev


class DecayTests(unittest.TestCase):
    def test_all_modes_both_charge_orders(self):
        seen = set()
        for a in ("e", "mu", "h"):
            for b in ("e", "mu", "h"):
                r = classify(explicit(a, b))
                self.assertEqual((r["status"], r["source"], r["tau_minus"]["mode"], r["tau_plus"]["mode"]),
                                 ("ok", "explicit_553", a, b))
                self.assertEqual(r["tau_minus"]["prongs"], 1)
                self.assertEqual(r["mass_upsilon"], 9.46)
                self.assertAlmostEqual(r["mass_tautau"], 2 * math.hypot(4., 1.776))
                json.dumps(r, allow_nan=False)
                seen.add(r["channel"])
        self.assertEqual(seen, set(CHANNELS))

    def test_scattered_e_and_neutrinos_do_not_enter_visible_pair(self):
        ev = explicit("e", "e") + [part(11, 1, px=90.)]
        got = classify(ev)
        self.assertEqual(got["mass_visible"], 2.)
        self.assertEqual(got["tau_minus"]["visible_p4"], [1., 0., 0., 1.])

    def test_hadron_and_conversion_leptons_do_not_define_prompt_mode(self):
        ev = explicit("h", "h")
        ev[3]["status"] = 2                               # pi- -> mu- nubar
        ev.extend([part(13, 1, [3]), part(-14, 1, [3])])
        gamma = len(ev)
        ev.extend([part(22, 2, [1]), part(11, 1, [gamma]), part(-11, 1, [gamma])])
        r = classify(ev)
        self.assertEqual(r["channel"], "hh")
        self.assertEqual(r["tau_minus"]["prongs"], 3)
        ev[-2]["status"] = ev[-1]["status"] = 0           # Geant conversion instead
        ev[gamma]["status"] = 1
        self.assertEqual(classify(ev)["tau_minus"]["prongs"], 1)

    def test_copies_and_explicit_virtual_w(self):
        ev = [part(553, 2), part(553, 2, [0], mass=9.46),
              part(15, 2, [1]), part(-15, 2, [1]), part(15, 2, [2]), part(22, 1, [2], py=1.),
              part(-24, 2, [4]), part(16, 1, [4]), part(11, 1, [6]), part(-12, 1, [6])]
        add_decay(ev, 3, "mu")
        r = classify(ev)
        self.assertEqual(r["channel"], "emu")
        self.assertEqual(r["tau_minus"]["visible_indices"], [5, 8])
        self.assertEqual(r["tau_minus"]["visible_p4"], [0., 1., 0., 1.])

    def test_wrong_sign_or_partial_decay_is_accounted_for(self):
        ev = explicit()
        ev[4]["pdg"] *= -1  # electron daughter but wrong light-neutrino flavour sign
        self.assertEqual(classify(ev)["status"], "unclassified")
        ev = explicit()
        ev[3]["mass"] = float("nan")
        self.assertEqual(classify(ev)["reason"], "invalid_kinematics")
        ev = explicit()
        ev[0]["parents"] = [-1]
        self.assertEqual(classify(ev)["reason"], "invalid_parent_index")

    def test_nonunique_parent_and_shared_descendant(self):
        ev = explicit()
        ev.append(part(15, 2, [0]))
        self.assertEqual(classify(ev)["status"], "ambiguous")
        ev = explicit()
        ev.append(part(22, 1, [1, 2]))
        self.assertEqual(classify(ev)["reason"], "shared_tau_descendant")

    def test_multineutrino_counts_species_and_four_vector_conservation(self):
        # Two taus at rest in this unit test. Every massless daughter has E=|p|.
        # The negative leg contains two non-collinear neutrinos, the positive one one.
        ev = [part(553, 2, mass=2*(2 + math.sqrt(2))),
              part(15, 2, [0], mass=2 + math.sqrt(2)),
              part(-15, 2, [0], mass=2 + math.sqrt(2)),
              part(11, 1, [1], px=-1, py=-1), part(16, 1, [1], px=1),
              part(-12, 1, [1], py=1), part(211, 1, [2], pz=(2+math.sqrt(2))/2),
              part(-16, 1, [2], pz=-(2+math.sqrt(2))/2)]
        r = classify(ev)
        self.assertEqual(r["invisible_count"], 3)
        self.assertEqual(r["tau_minus"]["neutrino_pdg_counts"], {"16": 1, "-12": 1})
        self.assertEqual(r["tau_plus"]["neutrino_pdg_counts"], {"-16": 1})
        self.assertEqual(r["tau_minus"]["invisible_indices"], [4, 5])
        self.assertAlmostEqual(r["tau_minus"]["mass_invisible"], math.sqrt(2))
        self.assertEqual(r["tau_plus"]["mass_invisible"], 0.)
        self.assertGreater(r["mass_invisible"], 0.)
        visible = [sum(k) for k in zip(r["tau_minus"]["visible_p4"], r["tau_plus"]["visible_p4"])]
        total = [sum(k) for k in zip(visible, r["invisible_p4"])]
        for value, expected in zip(total, (0., 0., 0., r["mass_tautau"])):
            self.assertAlmostEqual(value, expected)
        ev += [part(14, 0, [3]), part(16, 1)]  # unrelated and transport neutrinos
        self.assertEqual(classify(ev)["invisible_count"], 3)

    def test_secondary_generator_neutrino_is_counted(self):
        ev = explicit("h", "h")
        ev[3]["status"] = 2
        ev.extend([part(13, 1, [3]), part(-14, 1, [3])])
        r = classify(ev)
        self.assertEqual(r["channel"], "hh")
        self.assertEqual(r["tau_minus"]["neutrino_pdg_counts"], {"16": 1, "-14": 1})
        self.assertEqual(r["invisible_count"], 3)
        self.assertIsNone(classify([])["invisible_p4"])

    def test_submode_counts_decayed_and_stable_neutrals_without_double_counting(self):
        ev = explicit("h", "mu")
        ev[3]["pdg"] = -321
        i = len(ev)
        ev.extend([part(111, 2, [1]), part(111, 2, [i]), part(22, 1, [i+1], px=2),
                   part(22, 1, [i+1], px=-2), part(111, 1, [1]), part(130, 1, [1])])
        left, right = (classify(ev)[s] for s in ("tau_minus", "tau_plus"))
        self.assertEqual((left["submode"], right["submode"]), ("h1p2pi0", "mu"))
        self.assertEqual(left["n_charged_kaons"], 1)
        self.assertEqual(left["n_charged_pions"], 0)
        self.assertEqual(left["visible_pdg_counts"], {"-321": 1, "22": 2, "111": 1, "130": 1})
        self.assertEqual(left["visible_species_counts"], {"K-": 1, "gamma": 2, "pi0": 1, "K0L": 1})
        self.assertEqual(left["visible_indices"], [3, i+2, i+3, i+4, i+5])

    def test_slight_graph_is_specific_and_opt_in(self):
        ev = implicit()
        self.assertEqual(classify(ev)["reason"], "missing_upsilon")
        r = classify(ev, allow_slight_vertex=True)
        self.assertEqual((r["source"], r["channel"], r["mass_upsilon"]),
                         ("slight_gamma_p_vertex", "muh", None))
        self.assertAlmostEqual(r["mass_tautau"], 2 * math.hypot(4., 1.776))
        for which in (0, 1, 3, 4, 6):
            changed = implicit()
            changed[which]["pdg"] = 211
            self.assertEqual(classify(changed, allow_slight_vertex=True)["status"], "unclassified")
        ev.append(part(211, 1, [1, 3]))  # nonexclusive vertex
        self.assertIsNone(classify(ev, allow_slight_vertex=True)["channel"])


class KinematicTests(unittest.TestCase):
    def test_q2_w_and_recoil_transfer(self):
        ev = implicit()
        # Non-collinear scattered electron ensures nonzero Q².
        ev[2]["px"] = 0.25
        g = kinematics(ev)
        p, pp, k, kp = [math.hypot(*[ev[i][j] for j in ("mass", "px", "py", "pz")])
                        for i in (3, 4, 0, 2)]
        q0 = k-kp
        self.assertAlmostEqual(g["Q2"], 2**2+.25**2-q0*q0)
        self.assertAlmostEqual(g["abs_t"], 10**2-(p-pp)**2)
        self.assertAlmostEqual(g["W"]**2, .938**2 + 2*(p*q0 + 130.*2) - g["Q2"])
        self.assertAlmostEqual(g["inelasticity"], (p*q0 + 130.*2)/(p*k + 130.*9))

    def test_missing_or_nonunique_lepton_proton(self):
        ev = implicit()
        ev[2]["parents"] = []
        self.assertIsNone(kinematics(ev)["W"])
        self.assertIsNotNone(kinematics(ev)["abs_t"])
        ev = implicit()
        ev.append(ev[2].copy())
        self.assertIsNone(kinematics(ev)["Q2"])
        ev = implicit()
        ev.append(ev[4].copy())
        self.assertIsNone(kinematics(ev)["abs_t"])
        self.assertIsNotNone(kinematics(ev)["W"])
