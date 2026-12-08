"""Generator decay checks on one representative independent event sample.

Never pool repeated PID runs or the paired 9x275 optics. add() needs only the
generator classification (no detector inputs, fits or acceptance selection).
"""
from bisect import bisect_right
from collections import Counter
import math

import numpy as np

MODES = ("e", "mu", "h")
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2))
_X = tuple(i/20 for i in range(21)) + (1.01,)
_ANGLE = tuple(i/10 for i in range(-10, 11))

# Manually transcribed from the current fit entries Γ5 and Γ3 in PDG's listing.
PDG = {
    "doi": "10.1142/S0217751X26300115",
    "listing": "https://pdg.lbl.gov/2026/listings/rpp2026-list-tau.pdf#page=6",
    "fit": "PDG 2026 / HFLAV, Γ5 and Γ3, including radiative variants",
    "e": {"value": .1785, "error": .0004},
    "mu": {"value": .1737, "error": .0004},
}
REFERENCE = np.array([PDG["e"]["value"], PDG["mu"]["value"], 1-PDG["e"]["value"]-PDG["mu"]["value"]])


def _chi2_tail(x, df):
    """Upper chi² tail for the small integer degrees of freedom used here."""
    if x == 0:
        return 1.
    z = x / 2
    a = .5 if df % 2 else 1.
    result = math.erfc(math.sqrt(z)) if df % 2 else math.exp(-z)
    while a < df/2:
        result += math.exp(a*math.log(z)-z-math.lgamma(a+1))
        a += 1
    return min(1., result)


def _test(statistic, df, available=True, reason=None):
    x = float(max(0., statistic)) if statistic is not None else None
    return {"statistic": x, "df": int(df), "p_value": _chi2_tail(x, df) if available and x is not None and df>0 else None,
            "status": "asymptotic" if available and x is not None and df>0 else "unavailable", "reason": reason}


def _pearson(obs, expected, df):
    obs, expected = np.asarray(obs), np.asarray(expected)
    if (expected <= 0).any():
        return _test(None, df, False, "empty margin or sample")
    x = np.sum((obs-expected)**2/expected)
    dense = bool(np.min(expected) >= 5)
    return _test(x, df, dense, None if dense else "at least one expected count below five")


def _hist(edges):
    return {"edges": list(edges), "counts": [0]*(len(edges)-1), "underflow": 0, "overflow": 0}


def _fill(h, value):
    # Include the last endpoint for a bounded angular variable.
    edges = h["edges"]
    if value < edges[0]:
        h["underflow"] += 1
    elif value > edges[-1]:
        h["overflow"] += 1
    else:
        h["counts"][min(bisect_right(edges, value)-1, len(edges)-2)] += 1


def _finished_hist(h, reference=None):
    n = sum(h["counts"]) + h["underflow"] + h["overflow"]
    return {**h, "available": n, "fractions": [i/n if n else None for i in h["counts"]],
            "reference": reference, "status": "available" if n else "unavailable"}


def _dot(a, b):
    return math.fsum((a[3]*b[3], -a[0]*b[0], -a[1]*b[1], -a[2]*b[2]))


def _sum(a, b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def _energy_angle(lepton, tau, pair):
    # In the tau rest frame, the pair 3-momentum points opposite the tau
    # helicity axis (the tau direction in the tau-pair rest frame).
    m2 = _dot(tau,tau)
    if m2 <= 0:
        return None, None
    mass = math.sqrt(m2)
    el, eq = _dot(lepton,tau)/mass, _dot(pair,tau)/mass
    x = 2*el/mass
    p2l, p2q = el*el-_dot(lepton,lepton), eq*eq-_dot(pair,pair)
    if min(p2l,p2q) <= 0:
        return x, None
    c = (_dot(lepton,pair)-el*eq)/math.sqrt(p2l*p2q)
    if abs(c) > 1.+1e-6:
        return x, None
    return x, min(1.,max(-1.,c))


def _michel_bin_probabilities():
    # Massless charged lepton, V-A at tree level, integrated over solid angle.
    # F(x)=2x^3-x^4 is the integral of 2x²(3−2x), 0 <= x <= 1.
    def cdf(x):
        x = min(1.,max(0.,x))
        return 2*x**3-x**4
    return [cdf(b)-cdf(a) for a,b in zip(_X[:-1],_X[1:])]


def _primary_p4(parts, leg, i):
    """Find the unique stable signed lepton with a lepton/W-only path to its signed tau.

    Stable leptons from photon conversion or leptonic hadron decays are excluded.
    With ambiguous ancestry no lepton energy or helicity angle is returned.
    """
    sign = 1-2*i
    pid = sign*(11 if leg["mode"]=="e" else 13)
    found = []
    for idx in leg.get("visible_indices", ()):
        if parts[idx]["pdg"]!=pid:
            continue
        seen, family, todo = set(),set(),list(parts[idx]["parents"])
        while todo:
            a=todo.pop()
            if a in seen:
                continue
            seen.add(a)
            parent=parts[a]
            if parent["pdg"]==sign*15:
                family.add(a)
            elif parent["pdg"]==pid or abs(parent["pdg"])==24:
                todo.extend(parent["parents"])
        if len(family)==1:
            found.append((idx,family.pop()))
    if len(found)!=1:
        return None, None
    def p4(k):
        p=parts[k]
        xyz=tuple(p[t] for t in ("px","py","pz"))
        return (*xyz, math.hypot(*xyz, p["mass"]))
    a,b=found[0]
    return p4(a),p4(b)


def _rest_collection():
    return {m: {"x": _hist(_X), "costheta": _hist(_ANGLE), "excluded": Counter(),
                "minus_angle": _hist(_ANGLE), "plus_angle": _hist(_ANGLE)} for m in ("e","mu")}


def _record(h,x,c,i):
    if x is not None and math.isfinite(x):
        _fill(h["x"],x)
    else:
        h["excluded"]["invalid_energy"] += 1
    if c is None or not math.isfinite(c):
        h["excluded"]["undefined_helicity_axis_or_angle"] += 1
    else:
        _fill(h["costheta"],c)
        _fill(h["minus_angle" if i == 0 else "plus_angle"],c)


def _merge_hist(a,b):
    a["counts"] = [x+y for x,y in zip(a["counts"],b["counts"],strict=True)]
    for key in ("underflow","overflow"):
        a[key] += b[key]


class DecayCheck:
    """Accumulate one row per *unselected* generator event, preserving failures."""

    def __init__(self):
        self.table = np.zeros((3,3),dtype=np.int64)
        self.unresolved = Counter()
        self.rest = _rest_collection()
        self.three_body = _rest_collection()
        self.angle_pair = np.zeros((len(_ANGLE)-1,len(_ANGLE)-1), dtype=np.int64)
        self.moments = np.zeros(5)

    def merge(self,other):
        """Merge disjoint files of the same physics sample. Preserve all raw counts."""
        self.table += other.table
        self.unresolved.update(other.unresolved)
        self.angle_pair += other.angle_pair
        self.moments += other.moments
        for collection, other_collection in ((self.rest,other.rest),(self.three_body,other.three_body)):
            for m,h in collection.items():
                for k in ("x","costheta","minus_angle","plus_angle"):
                    _merge_hist(h[k], other_collection[m][k])
                h["excluded"].update(other_collection[m]["excluded"])
        return self

    def add(self, truth, particles=None):
        """Accept truth.classify output plus its optional generator particle list.

        Pass the particle list to resolve the bare prompt lepton in radiative decays.
        Stored classified rows without it still permit pure three-body spectra.
        """
        if truth.get("status") != "ok":
            self.unresolved[truth.get("reason") or truth.get("status") or "unknown"] += 1
            return
        legs = [truth[k] for k in ("tau_minus","tau_plus")]
        a,b = [MODES.index(leg["mode"]) for leg in legs]
        expected_channel = "".join(MODES[i] for i in sorted((a,b)))
        if expected_channel != truth["channel"]:
            raise ValueError("signed generator legs inconsistent with six-channel assignment")
        self.table[a,b] += 1
        kinematics_ok = all(leg.get(key) is not None for leg in legs for key in ("visible_p4","invisible_p4"))
        if kinematics_ok:
            parents = [_sum(v["visible_p4"],v["invisible_p4"]) for v in legs]
            pair = _sum(*parents)
        angles = []
        for i,leg in enumerate(legs):
            m = leg["mode"]
            if m not in self.rest:
                continue
            h, control = self.rest[m], self.three_body[m]
            sign = 1-2*i
            pdg = 11 if m == "e" else 13
            three = (leg.get("visible_pdg_counts") == {str(sign*pdg):1} and
                     leg.get("neutrino_pdg_counts") == {str(sign*16):1,str(-sign*(pdg+1)):1})
            if not three:
                control["excluded"]["not_exclusive_three_body_or_missing_species"] += 1
            if not kinematics_ok:
                h["excluded"]["missing_kinematics"] += 1
                if three: control["excluded"]["missing_kinematics"] += 1
                continue
            if particles is not None:
                lep, tau = _primary_p4(particles,leg,i)
            elif three:
                lep,tau = leg["visible_p4"],parents[i]
            else:
                lep,tau = None,None
            if lep is None:
                h["excluded"]["missing_or_ambiguous_prompt_lepton"] += 1
                if three: control["excluded"]["missing_or_ambiguous_prompt_lepton"] += 1
                continue
            x,c = _energy_angle(lep,tau,pair)
            _record(h,x,c,i)
            if three: _record(control,x,c,i)
            if c is not None and math.isfinite(c): angles.append((i,c))
        if len(angles)==2:
            a,b = (row[1] for row in angles)
            indices = [min(len(_ANGLE)-2,max(0,bisect_right(_ANGLE,v)-1)) for v in (a,b)]
            self.angle_pair[tuple(indices)] += 1
            self.moments += (a,b,a*a,b*b,a*b)

    def result(self):
        table, ref = self.table, REFERENCE
        n = int(table.sum())
        minus, plus = table.sum(axis=1), table.sum(axis=0)
        # v = average of the two single-leg mode indicator vectors in an event.
        # Use their event-cluster covariance, never treat 2*N legs as independent trials.
        means = (minus+plus)/(2*n) if n else np.zeros(3)
        eye = np.eye(3)
        vcov = np.zeros((3,3))
        if n >= 2:
            for i,j in np.ndindex(3,3):
                d = (eye[i]+eye[j])/2-means
                vcov += table[i,j]*np.outer(d,d)/(n*(n-1))
        modes = {}
        for i,m in enumerate(MODES):
            vm, vp = int(minus[i]), int(plus[i])
            # D = I_minus - I_plus per event; sum D² counts discordant pairs.
            d = vm-vp
            discordant = vm+vp-2*int(table[i,i])
            sd = math.sqrt(max(0.,discordant-d*d/n)/(n*(n-1))) if n>=2 else None
            modes[m] = {
                "n_minus":vm, "n_plus":vp, "n_legs":vm+vp,
                "fraction_minus":vm/n if n else None, "fraction_plus":vp/n if n else None,
                "fraction":float(means[i]) if n else None, "se":math.sqrt(vcov[i,i]) if n>=2 else None,
                "charge_difference":d/n if n else None, "charge_difference_se":sd,
                "reference":float(ref[i]), "reference_se":PDG[m]["error"] if m in PDG else None}
        channels = {}
        obs_pair, ref_pair = [], []
        for i,j in PAIRS:
            c = MODES[i]+MODES[j]
            obs = int(table[i,j] + (table[j,i] if i!=j else 0))
            p = obs/n if n else None
            prob = float(ref[i]*ref[j]*(2 if i!=j else 1))
            channels[c] = {"n":obs,"fraction":p,"se":math.sqrt(p*(1-p)/n) if n else None,
                           "reference":prob,"expected":n*prob}
            obs_pair.append(obs)
            ref_pair.append(n*prob)
        fixed = _pearson(obs_pair,ref_pair,5)
        independence = _pearson(table, np.outer(minus,plus)/max(1,n), 4)
        # Bowker symmetry: wait for populated off-diagonal pairs. Conditioning
        # on each discordant total gives equal expected occupancies under exchange.
        discord = [(int(table[i,j]),int(table[j,i])) for i,j in ((0,1),(0,2),(1,2))]
        possible = [p for p in discord if sum(p)>0]
        exchange = _test(sum((x-y)**2/(x+y) for x,y in possible), len(possible),
                         len(possible)==3 and min((sum(p) for p in possible),default=0)>=10,
                         "each orientation needs an expected count of five" if len(possible)!=3 or min((sum(p) for p in possible),default=0)<10 else None)
        v = vcov[:2,:2]
        available = n>=2 and np.linalg.matrix_rank(v)==2 and min(minus+plus)>=10
        d = means[:2]-ref[:2]
        marginal = (_test(d.dot(np.linalg.solve(v,d)),2) if available else
                    _test(None,2,False,"insufficient counts or rank-deficient event covariance"))
        def rest_output(collection):
            out = {}
            for m,h in collection.items():
                out[m] = {k:_finished_hist(h[k], _michel_bin_probabilities() if k=="x" else None)
                          for k in ("x","costheta","minus_angle","plus_angle")}
                out[m]["excluded"] = dict(h["excluded"])
            return out
        paired = int(self.angle_pair.sum())
        rho = None
        if paired>1:
            x,y,xx,yy,xy = self.moments / paired
            sig = max(0.,xx-x*x)*max(0.,yy-y*y)
            if sig>0: rho = float(np.clip((xy-x*y)/math.sqrt(sig),-1,1))
        return {
            "generated": n+sum(self.unresolved.values()), "classified":n, "unresolved":dict(self.unresolved),
            "status": "no_classified_events" if not n else "conditional_on_classified" if self.unresolved else "complete",
            "mode_order": list(MODES), "signed_counts": table.tolist(), "modes":modes, "channels":channels,
            "event_cluster_covariance_of_mean":vcov.tolist() if n>=2 else None,
            "tests":{"pdg_single_legs":marginal,"pdg_six_channels":fixed,
                     "charge_exchange_symmetry":exchange, "signed_mode_independence":independence},
            "pdg_reference":PDG, "rest_frame":rest_output(self.rest), "rest_frame_three_body":rest_output(self.three_body),
            "leptonic_angle_pair":{"edges":list(_ANGLE),"counts":self.angle_pair.tolist(),"n_events":paired,
                                   "pearson_r":rho,"moments_x_y_xx_yy_xy":self.moments.tolist(),
                                   "interpretation":"descriptive correlation in events with two identified bare generator leptons; row tau-minus, column tau-plus; no assumed spin model"},
            "assumptions":[
                "One unweighted, independent event per input row. Missing classifications are reported separately. No reconstructed selection.",
                "One sample at a time. High-acceptance and high-divergence 9x275 use paired generators; never add them or their test statistics.",
                "PDG-fit central values fixed in comparisons. h=1-Be-Bmu. No e/mu fit covariance was used; no independent uncertainty is assigned to h. Radiative leptonic modes belong to e/mu.",
                "The six-class reference assumes independent flavour choices with equal charge-conjugate rates. The signed-table Pearson and Bowker tests distinguish flavour association and charge exchange. They do not test spin correlations.",
                "Energy x=2E*/m_tau and cos(theta*) use the charged lepton in the tau rest frame. The helicity axis is its parent tau direction in the tau-pair rest frame. Use bare stable prompt charged leptons, including radiative decays. The separate three-body control requires exactly one terminal lepton and its two neutrinos.",
                "Massless tree-level V-A Michel probabilities are energy shape guides integrated over angles. The massive muon has x_min=2m_mu/m_tau and x_max=1+(m_mu/m_tau)^2. No precision QED, finite-mass or spin null is imposed. Histograms are normalized including flows."
            ]}
