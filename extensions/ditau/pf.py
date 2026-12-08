"""Event-level detector momentum balance using EICrecon's minimal EFZero inputs."""
from math import cos, fsum, hypot, isfinite, sin, sqrt

from .observables import CROSSING_ANGLE, ME, MP


def _p4(p):
    """Stored measured energy and momentum. Allow finite spacelike residuals."""
    v = (p["px"], p["py"], p["pz"], p["energy"])
    return v if all(map(isfinite, v)) and v[3] >= 0 else None


def _possible_duplicate(a, b):
    """Conservative overlap veto in cases where separate detector arms agree."""
    pa, pb = hypot(*a[:3]), hypot(*b[:3])
    return (pa > 0 and pb > 0 and abs(pa / pb - 1) < 0.10
            and sum(x * y for x, y in zip(a[:3], b[:3])) / (pa * pb) > cos(0.01))


def pf_balance(event, beam_e, beam_p):
    """All-charged + unmatched ECAL energy flow, plus double-tagged imbalance.

    Sum the *original* reconstructed tracks, independently of their assigned
    PID or selection as a tau daughter. Remove already counted tagger tracks;
    the unique backward electron and forward proton enter the tagged balance
    once each. The imbalance includes all unobserved activity and resolution.
    """
    tracks = [p for p in event["charged"] if not p["is_tagger_electron"]]
    neutrals = event["neutral"]
    result = dict(n_charged=len(tracks), n_neutral=len(neutrals), central_visible_p4=None,
                  central_pt=None, missing_p4=None, missing_pt=None, missing_mass2=None,
                  status="invalid_central_input")
    inputs = [_p4(p) for p in tracks + neutrals]
    if any(v is None for v in inputs):
        return result
    central = tuple(fsum(p[j] for p in inputs) for j in range(4))
    result.update(central_visible_p4=central, central_pt=hypot(*central[:2]))
    e, p = event["tagger_electrons"], event["recoil_protons"]
    if not e or len(e) != 1 or not p or len(p) != 1:
        return dict(result, status="no_unique_double_tag")
    ep, pp = _p4(e[0]), _p4(p[0])
    if ep is None or pp is None:
        return dict(result, status="invalid_tag")
    for track, vector in zip(tracks, inputs):
        if _possible_duplicate(vector, ep if track["charge"] < 0 else pp):
            return dict(result, status="possible_tag_overlap")
    ke, kp = sqrt(beam_e**2 - ME**2), sqrt(beam_p**2 - MP**2)
    incoming = (-kp * sin(CROSSING_ANGLE), 0., kp * cos(CROSSING_ANGLE) - ke, beam_e + beam_p)
    miss = tuple(a - b - c - d for a, b, c, d in zip(incoming, ep, pp, central))
    return dict(result, status="double_tag", missing_p4=miss, missing_pt=hypot(*miss[:2]),
                missing_mass2=miss[3]**2 - sum(x*x for x in miss[:3]))
