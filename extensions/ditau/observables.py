"""Geometric signal matching and tagged electron–proton kinematic diagnostics."""
import math

MATCH_DR = 0.3
CROSSING_ANGLE = 0.025  # radians, IP6 ab_crossing_angle in the campaign run metadata
ME, MP = 0.00051099895, 0.938272088


def matched_pair(truth, reco):
    """Match the two *visible* axes by signed leg, irrespective of assigned PID."""
    if truth["status"] != "ok" or reco["channel"] is None:
        return None
    by_charge = {p["charge"]: p for p in reco["legs"]}
    distances = []
    for charge, name in ((-1, "tau_minus"), (1, "tau_plus")):
        px, py, pz, _ = truth[name]["visible_p4"]
        pt = math.hypot(px, py)
        leg = by_charge[charge]
        if pt == 0 or leg["eta"] is None or leg["phi"] is None:
            return None
        distances.append(math.hypot(math.asinh(pz/pt) - leg["eta"],
                                    math.remainder(math.atan2(py, px) - leg["phi"], 2*math.pi)))
    return max(distances) < MATCH_DR


def _squared(p):
    x, y, z, e = p
    return e*e - (x*x + y*y + z*z)


def _combine(a, b, sign):
    return tuple(x + sign*y for x, y in zip(a, b, strict=True))


def _unique(candidates, mass):
    if not candidates or len(candidates) != 1:
        return None
    p = [candidates[0][k] for k in ("px", "py", "pz")]
    if not all(map(math.isfinite, p)):
        return None
    return (*p, math.hypot(*p, mass))


def tagged_kinematics(electrons, protons, beam_e, beam_p):
    """Use only nominal beams and unique detector candidates in the lab frame."""
    pe, pp = math.sqrt(beam_e**2-ME**2), math.sqrt(beam_p**2-MP**2)
    k = (0., 0., -pe, beam_e)
    p = (-pp*math.sin(CROSSING_ANGLE), 0., pp*math.cos(CROSSING_ANGLE), beam_p)
    e1, p1 = _unique(electrons, ME), _unique(protons, MP)
    out = dict(W=None, Q2=None, abs_t=None, missing_mass2=None,
               n_electron_tags=None if electrons is None else len(electrons),
               n_proton_tags=None if protons is None else len(protons), recoil_p4=None)
    if p1:
        out["abs_t"] = max(0., -_squared(_combine(p, p1, -1)))
    if e1:
        q = _combine(k, e1, -1)
        out["Q2"] = max(0., -_squared(q))
        hadrons = _combine(p, q, 1)
        w2 = _squared(hadrons)
        out["W"] = math.sqrt(w2) if w2 >= 0 else None
        if p1:
            out["recoil_p4"] = _combine(hadrons, p1, -1)
            out["missing_mass2"] = _squared(out["recoil_p4"])
    return out

def invisible_balance(truth, reco, detector, pf):
    """Compare the sum of tau neutrinos to two observed missing-momentum estimators.

    Both experimental estimates require unique e' and p' tags. Candidate
    balance subtracts only the two selected visible legs. PF balance includes
    the entire measured EFZero final state. Neither estimate separates neutrinos.
    """
    nu = truth["invisible_p4"]
    out = dict(truth_pt=math.hypot(*nu[:2]) if nu is not None else None,
               truth_mass2=_squared(nu) if nu is not None else None,
               tagged_missing_pt=None, tagged_missing_mass2=None,
               pf_missing_pt=pf["missing_pt"], pf_missing_mass2=pf["missing_mass2"])
    p4 = detector["recoil_p4"]
    if p4 is not None and reco["channel"] is not None and pf["status"] != "possible_tag_overlap":
        missing = tuple(p4[j] - sum(leg[k] for leg in reco["legs"])
                        for j,k in enumerate(("px","py","pz","energy")))
        out.update(tagged_missing_pt=math.hypot(*missing[:2]), tagged_missing_mass2=_squared(missing))
    return out
