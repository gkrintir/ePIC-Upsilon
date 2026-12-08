"""Reconstruct a single opposite-charge visible ditau pair from detector inputs.

Every central track above threshold must belong to one of the two legs or to
an explicitly allowed beam remnant. Identification uses the *supplied* PID
hypotheses; their upstream performance (especially muon vs pion ID) must be
assessed separately. No MC relation, generated tau, or Upsilon mass is used.
"""
from dataclasses import asdict, dataclass
from itertools import combinations
import math


# Mass hypotheses [GeV]. PID signs are immaterial; charge is measured separately.
_MASS = {11: 0.000510999, 13: 0.1056584, 211: 0.1395704, 321: 0.493677}
_ORDER = {"e": 0, "mu": 1, "h": 2}


@dataclass(frozen=True)
class RecoConfig:
    """Starting cuts for a signal study, not a calibrated ePIC tau tagger."""
    min_track_pt: float = 0.15
    max_track_abs_eta: float = 3.5
    hadronic_prongs: tuple = (1, 3, 5)
    prong_cone: float = 0.6
    max_leg_mass: float = 1.8
    min_leg_separation: float = 0.6
    allow_scattered_electron: bool = True
    scattered_electron_max_eta: float = -2.0
    forward_proton_min_eta: float = 2.5
    dress_photons: bool = False
    photon_cone: float = 0.3
    min_photon_energy: float = 0.1

    def __post_init__(self):
        for name in ("min_track_pt", "max_track_abs_eta", "prong_cone",
                     "max_leg_mass", "photon_cone"):
            if not math.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f"{name} must be finite and positive")
        for name in ("min_leg_separation", "min_photon_energy"):
            if not math.isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f"{name} must be finite and nonnegative")
        if (not math.isfinite(self.scattered_electron_max_eta) or
                not math.isfinite(self.forward_proton_min_eta)):
            raise ValueError("beam-remnant eta thresholds must be finite")
        if not self.hadronic_prongs or not set(self.hadronic_prongs) <= {1, 3, 5}:
            raise ValueError("hadronic_prongs must be a nonempty subset of (1,3,5)")

    def to_dict(self):
        return asdict(self)


def _p4(px, py, pz, energy):
    pt = math.hypot(px, py)
    return dict(px=px, py=py, pz=pz, energy=energy, pt=pt,
                eta=math.asinh(pz/pt) if pt > 0 else None,
                phi=math.atan2(py, px) if pt > 0 else None,
                mass=math.sqrt(max(energy**2 - pt**2 - pz**2, 0.0)))


def _object(obj, index, neutral=False):
    """Build kinematics, rejecting broken records. Beam-axis entries have no eta."""
    px, py, pz = (float(obj[k]) for k in ("px", "py", "pz"))
    charge, pdg = float(obj["charge"]), float(obj["pdg"])
    if (not all(map(math.isfinite, (px, py, pz, charge, pdg))) or
            not pdg.is_integer() or charge not in ((0,) if neutral else (-1, 1))):
        raise ValueError("nonfinite kinematics or invalid PID/charge")
    pdg = abs(int(pdg))
    return dict(_p4(px, py, pz, math.hypot(px, py, pz, _MASS.get(pdg, 0.0))),
                index=index, pdg=pdg, charge=int(charge))


def _sum(objects):
    return _p4(*(sum(x[k] for x in objects) for k in ("px", "py", "pz", "energy")))


def _dr(a, b):
    if a["eta"] is None or b["eta"] is None:
        return math.inf
    return math.hypot(a["eta"]-b["eta"],
                      math.remainder(a["phi"]-b["phi"], 2.0*math.pi))


def _leg(group, cfg):
    apids = [x["pdg"] for x in group]
    q = sum(x["charge"] for x in group)
    if abs(q) != 1:
        return None
    if len(group) == 1 and apids[0] in (11, 13):
        mode = "e" if apids[0] == 11 else "mu"
    elif len(group) in cfg.hadronic_prongs and all(p in (211, 321) for p in apids):
        mode = "h"
    else:
        return None
    vec = _sum(group)
    if vec["mass"] > cfg.max_leg_mass or any(_dr(x, vec) > cfg.prong_cone for x in group):
        return None
    return dict(vec, mode=mode, charge=q, prongs=len(group),
                track_indices=[x["index"] for x in group], photon_indices=[])


def _pairs(tracks, cfg):
    """Exact two-leg partitions. Fix the first track to leg A to remove permutations."""
    sizes = set(cfg.hadronic_prongs) | {1}
    for n in sorted(sizes):
        if len(tracks)-n not in sizes:
            continue
        for rest in combinations(range(1, len(tracks)), n-1):
            ix = {0, *rest}
            a = _leg([tracks[i] for i in sorted(ix)], cfg)
            if a is None:
                continue
            b = _leg([x for i, x in enumerate(tracks) if i not in ix], cfg)
            if b and a["charge"] == -b["charge"] and _dr(a, b) >= cfg.min_leg_separation:
                yield sorted((a, b), key=lambda x: x["charge"])


def _dress(legs, photons, cfg):
    """Assign each eligible photon once, using the two original charged axes."""
    assigned = [[], []]
    for x in photons:
        if x["pdg"] != 22 or x["energy"] < cfg.min_photon_energy:
            continue
        d = [_dr(leg, x) for leg in legs]
        i = 0 if d[0] < d[1] else 1
        if (d[0] != d[1] and d[i] <= cfg.photon_cone and legs[i]["mode"] == "h"):
            assigned[i].append(x)
    for leg, photons in zip(legs, assigned):
        if photons:
            leg.update(_sum([leg, *photons]))
            leg["photon_indices"] = [p["index"] for p in photons]


def reconstruct(charged, neutral=(), config=None):
    """Return a JSON-serializable outcome, including failures in the denominator.

    Inputs are particle dictionaries with pdg, charge and px/py/pz [GeV].
    For optional dressing pass *track-subtracted* neutral photon hypotheses,
    never an inclusive list of calorimeter clusters. Passing no photons with
    dressing enabled is appropriate only for a measured empty collection.
    """
    cfg = config if isinstance(config, RecoConfig) else RecoConfig(**(config or {}))
    diag = {"n_input_tracks": len(charged), "n_central_tracks": 0, "n_unknown_pid": 0,
            "forward_proton_indices": [], "tagger_electron_indices": [],
            "scattered_electron_index": None}
    out = {"channel": None, "legs": [], "mass_visible": None, "diagnostics": diag}

    def failed(reason):
        return dict(out, status=reason)

    tracks = []
    for i, obj in enumerate(charged):
        try:
            x = _object(obj, i)
        except (ValueError, KeyError, TypeError, OverflowError):
            return failed("invalid_charged_input")
        if obj.get("is_tagger_electron", False):
            diag["tagger_electron_indices"].append(i)
            continue
        if (x["pt"] < cfg.min_track_pt or x["eta"] is None or
                abs(x["eta"]) > cfg.max_track_abs_eta):
            continue
        diag["n_central_tracks"] += 1
        if x["pdg"] == 2212 and x["charge"] == 1 and x["eta"] >= cfg.forward_proton_min_eta:
            diag["forward_proton_indices"].append(i)
        else:
            tracks.append(x)
    if len(diag["forward_proton_indices"]) > 1:
        return failed("multiple_forward_protons")
    # Never promote unidentified tracks to muons, electrons or pions.
    diag["n_unknown_pid"] = sum(x["pdg"] == 0 for x in tracks)
    if any(x["pdg"] not in _MASS for x in tracks):
        return failed("unsupported_track_pid")
    if len(tracks) < 2:
        return failed("fewer_than_two_tracks")
    if len(tracks) > 2 * max(cfg.hadronic_prongs) + 1:
        return failed("too_many_tracks")
    charge = sum(x["charge"] for x in tracks)
    if charge == 0:
        spectators = [None]
    elif charge == -1 and cfg.allow_scattered_electron:
        spectators = [x["index"] for x in tracks
                      if x["pdg"] == 11 and x["charge"] == -1 and
                      x["eta"] <= cfg.scattered_electron_max_eta]
    else:
        spectators = []
    if not spectators:
        return failed("unbalanced_charge")

    solution = None
    for idx in spectators:
        for pair in _pairs([x for x in tracks if x["index"] != idx], cfg):
            if solution is not None:
                return failed("ambiguous_partition")
            solution = pair, idx
    if solution is None:
        return failed("no_valid_partition")

    legs, diag["scattered_electron_index"] = solution
    if cfg.dress_photons:
        try:
            photons = [_object(x, i, neutral=True) for i, x in enumerate(neutral)]
        except (ValueError, KeyError, TypeError, OverflowError):
            return failed("invalid_neutral_input")
        _dress(legs, photons, cfg)
        if any(x["mass"] > cfg.max_leg_mass for x in legs):
            return failed("dressed_leg_mass")
    pair = _sum(legs)
    return dict(out, status="selected", legs=legs, mass_visible=pair["mass"],
                pt_visible=pair["pt"],
                channel="".join(sorted((x["mode"] for x in legs), key=_ORDER.get)))
