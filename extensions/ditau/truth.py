"""Generator-only Υ(1S) → τ⁻τ⁺ decay labels. Four-vectors use (px, py, pz, E) in GeV.

A leg's weak decay defines its flavour; all stable visible generator descendants
define its momentum and charged prongs. Stop at generatorStatus=1, so Geant
conversions, pion decays in flight and other detector secondaries do not enter.
"""
import math

CHANNELS = ("ee", "emu", "mumu", "eh", "muh", "hh")
_NEUTRINOS = {12, 14, 16, 18}
_SPECIES = {11: "e-", -11: "e+", 13: "mu-", -13: "mu+", 22: "gamma",
            111: "pi0", 211: "pi+", -211: "pi-", 321: "K+", -321: "K-",
            130: "K0L", 310: "K0S", 311: "K0", -311: "anti-K0",
            2212: "p", -2212: "anti-p", 2112: "n", -2112: "anti-n"}


class _Invalid(Exception):
    def __init__(self, reason, status="unclassified"):
        self.reason = reason
        self.status = status


def _p4(p):
    x, y, z, m = (p[k] for k in ("px", "py", "pz", "mass"))
    if m < 0 or not all(map(math.isfinite, (x, y, z, m))):
        raise _Invalid("invalid_kinematics")
    return (x, y, z, math.hypot(x, y, z, m))


def _sum4(vectors):
    return [math.fsum(components) for components in zip(*vectors)]


def _mass(p4):
    x, y, z, energy = p4
    return math.sqrt(max(0.0, energy**2 - (x*x + y*y + z*z)))


def _charged(p):
    if p.get("charge") is not None and math.isfinite(p["charge"]):
        return abs(p["charge"]) > 0.5
    # Common stable generator products. IO supplies the EDM charge for others.
    pdg = abs(p["pdg"])
    if pdg in {11, 13, 211, 321, 2212}:
        return True
    if pdg in {22, 111, 130, 310, 311, 2112}:
        return False
    return None


def _signal(parts, children, generators, allow_vertex):
    ups = [i for i in generators if parts[i]["pdg"] == 553]
    if ups:
        pairs = []
        for index in ups:
            minus = [j for j in children[index] if parts[j]["pdg"] == 15]
            plus = [j for j in children[index] if parts[j]["pdg"] == -15]
            if len(minus) > 1 or len(plus) > 1:
                raise _Invalid("nonunique_tau_pair", "ambiguous")
            if minus and plus:
                pairs.append((index, minus[0], plus[0]))
        if len(pairs) > 1:
            raise _Invalid("nonunique_upsilon_decay", "ambiguous")
        if not pairs:
            raise _Invalid("no_upsilon_tau_pair")
        return "explicit_553", *pairs[0]

    if not allow_vertex:
        raise _Invalid("missing_upsilon")
    # The pinned SLIGHT signal record omits the meson. Require the documented
    # gamma*p -> p tau- tau+ vertex; this topology alone cannot identify a
    # resonance in continuum/background samples.
    def has(i, pdg, status):
        return parts[i]["pdg"] == pdg and parts[i]["status"] == status

    candidates = []
    for i in generators:
        if not has(i, 15, 2):
            continue
        parents = set(parts[i]["parents"])
        if len(parents) != 2:
            continue
        photon = next((j for j in parents if has(j, 22, 13)), None)
        beam = next((j for j in parents if has(j, 2212, 4)), None)
        if photon is None or beam is None:
            continue
        if not any(has(j, 11, 4) for j in parts[photon]["parents"]):
            continue
        siblings = children[photon] & children[beam]
        if any(set(parts[j]["parents"]) != parents for j in siblings):
            continue
        if len(siblings) != 3:
            continue
        plus = next((j for j in siblings if has(j, -15, 2)), None)
        recoil = next((j for j in siblings if has(j, 2212, 1)), None)
        if plus is not None and recoil is not None:
            candidates.append((i, plus))
    if len(candidates) > 1:
        raise _Invalid("nonunique_gamma_p_vertex", "ambiguous")
    if not candidates:
        raise _Invalid("no_slight_gamma_p_vertex")
    return "slight_gamma_p_vertex", None, *candidates[0]


def _leg(root, parts, children):
    sign = parts[root]["pdg"] // 15
    # Radiation can accompany a tau copy. Classify its last weak decay and
    # include visible radiation from the full leg when building the momentum.
    last, copies = root, set()
    while True:
        if last in copies:
            raise _Invalid("cyclic_tau_graph", "ambiguous")
        copies.add(last)
        sub = [j for j in children[last] if parts[j]["pdg"] == sign * 15]
        if not sub:
            break
        if len(sub) != 1:
            raise _Invalid("branched_tau_copy", "ambiguous")
        last = sub[0]
    # Allow an explicit W* in the generator tree. Never look through a photon
    # or a hadron for the prompt lepton defining the weak decay.
    pending = list(children[last])
    primaries, visited = set(), set()
    while pending:
        j = pending.pop()
        if j in visited:
            continue
        visited.add(j)
        if abs(parts[j]["pdg"]) == 24:
            pending.extend(children[j])
        else:
            primaries.add(sign * parts[j]["pdg"])
    if 16 not in primaries:
        raise _Invalid("no_primary_tau_neutrino")
    flavours = [mode for mode, lep, nu in (("e", 11, -12), ("mu", 13, -14))
                if lep in primaries and nu in primaries]
    hadron = any(100 <= abs(pdg) < 1_000_000_000 for pdg in primaries)
    if len(flavours) > 1 or (flavours and hadron):
        raise _Invalid("ambiguous_weak_decay", "ambiguous")
    if flavours:
        mode = flavours[0]
    elif hadron and not ({-12, -14} & primaries):
        mode = "h"
    else:
        raise _Invalid("unidentified_weak_decay")

    stable, seen, active = set(), set(), set()

    def visit(i):
        if i in active:
            raise _Invalid("cyclic_tau_graph", "ambiguous")
        if i in seen:
            return
        seen.add(i)
        if parts[i]["status"] == 1:
            stable.add(i)
            return
        if not children[i]:
            raise _Invalid("incomplete_tau_decay")
        active.add(i)
        for j in children[i]:
            visit(j)
        active.remove(i)

    visit(root)
    visible = sorted(i for i in stable if abs(parts[i]["pdg"]) not in _NEUTRINOS)
    if not visible:
        raise _Invalid("no_visible_daughters")
    invisible = sorted(stable.difference(visible))
    if not invisible:
        raise _Invalid("no_stable_neutrinos")
    neutrino_counts = {}  # Signed PDG IDs distinguish neutrinos and antineutrinos.
    for i in invisible:
        label = str(parts[i]["pdg"])
        neutrino_counts[label] = neutrino_counts.get(label, 0) + 1
    invisible_p4 = _sum4(_p4(parts[i]) for i in invisible)
    charged = [_charged(parts[i]) for i in visible]
    prongs = None if None in charged else sum(charged)
    n_pi0 = sum(abs(parts[i]["pdg"]) == 111 and
                not any(abs(parts[j]["pdg"]) == 111 for j in children[i]) for i in seen)
    species = {}
    for i in visible:
        pdg = str(parts[i]["pdg"])
        species[pdg] = species.get(pdg, 0) + 1
    p4 = _sum4(_p4(parts[i]) for i in visible)
    return {
        "mode": mode,
        "submode": mode if mode != "h" else f"h{prongs if prongs is not None else 'X'}p{n_pi0}pi0",
        "prongs": prongs,
        # Count the final copy of each explicit π0, including generator cascades.
        # It is a decay-history label; visible_p4 uses only stable particles.
        "n_pi0": n_pi0,
        "n_charged_pions": sum(species.get(k, 0) for k in ("211", "-211")),
        "n_charged_kaons": sum(species.get(k, 0) for k in ("321", "-321")),
        "visible_pdg_counts": species,
        "visible_species_counts": {_SPECIES.get(int(k), f"PDG({k})"): n for k, n in species.items()},
        "visible_indices": visible,
        "visible_p4": p4,
        "mass_visible": _mass(p4),
        "invisible_indices": invisible,
        "invisible_count": len(invisible),
        "neutrino_pdg_counts": neutrino_counts,
        "invisible_p4": invisible_p4,
        "mass_invisible": _mass(invisible_p4),
    }, seen


def classify(particles, *, allow_slight_vertex=False):
    """Classify one unweighted MC event, retaining an explicit failure reason.

    `allow_slight_vertex=True` is reserved for the known, exclusive SLIGHT signal
    samples. `mass_upsilon` requires an explicit 553; `mass_tautau` uses both
    parent tau momenta, including in the implicit-vertex record. No mass window
    is imposed. The signed tau keys distinguish charge-conjugate mixed modes.
    Invisible four-vectors sum every stable generator neutrino in the tau
    subtree, including neutrinos from generator-level secondary decays.
    """
    result = dict(status="unclassified", reason=None, source=None, channel=None,
                  mass_visible=None, mass_upsilon=None, mass_tautau=None,
                  pt2_tautau_lab=None, rapidity_tautau_lab=None,
                  invisible_p4=None, invisible_count=None, mass_invisible=None,
                  tau_minus=None, tau_plus=None)
    try:
        generators = [i for i, p in enumerate(particles) if p["status"] > 0]
        children = {i: set() for i in generators}
        for i in generators:
            for parent in particles[i]["parents"]:
                if parent < 0 or parent >= len(particles):
                    raise _Invalid("invalid_parent_index")
                if parent in children:
                    children[parent].add(i)
        source, upsilon, minus, plus = _signal(
            particles, children, generators, allow_slight_vertex)
        result["source"] = source
        if upsilon is not None:
            _p4(particles[upsilon])  # Validate the stored mass and momentum.
            result["mass_upsilon"] = particles[upsilon]["mass"]
        pair = _sum4(_p4(particles[i]) for i in (minus, plus))
        x, y, z, energy = pair
        result["mass_tautau"] = _mass(pair)
        result["pt2_tautau_lab"] = x*x + y*y
        if energy > abs(z):
            result["rapidity_tautau_lab"] = math.atanh(z/energy)
        left, lseen = _leg(minus, particles, children)
        right, rseen = _leg(plus, particles, children)
        if lseen & rseen:
            raise _Invalid("shared_tau_descendant", "ambiguous")
        order = ("e", "mu", "h")
        channel = "".join(sorted((left["mode"], right["mode"]), key=order.index))
        invisible = _sum4((left["invisible_p4"], right["invisible_p4"]))
        result.update(status="ok", channel=channel, tau_minus=left, tau_plus=right,
                      invisible_p4=invisible, mass_invisible=_mass(invisible),
                      invisible_count=left["invisible_count"] + right["invisible_count"],
                      mass_visible=_mass(_sum4([left["visible_p4"], right["visible_p4"]])))
    except _Invalid as exc:
        result.update(status=exc.status, reason=exc.reason)
    return result


def _dot(a, b):
    return math.fsum((a[3] * b[3], -a[0] * b[0], -a[1] * b[1], -a[2] * b[2]))


def kinematics(particles):
    """Invariant truth observables with the actual crossing angle and beam momenta.

    Q²=−(k−k′)², W²=(P+k−k′)², y=P·(k−k′)/P·k, |t|=−(P−P′)².
    The unique scattered electron must descend directly from the beam electron
    and the recoil proton from the beam proton. Missing or ambiguous particles
    invalidate only dependent observables. The virtual-photon EDM mass is signed
    and is never used to infer its energy.
    """
    def unique(pdg, status, parent=None):
        found = [i for i, p in enumerate(particles)
                 if p["pdg"] == pdg and p["status"] == status
                 and (parent is None or parent in p["parents"])]
        return found[0] if len(found) == 1 else None

    def p4(i):
        if i is not None:
            try:
                return _p4(particles[i])
            except _Invalid:
                pass
        return None

    def difference(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def nonnegative(x):
        # Rounding the EDM electron mass/momentum can give a tiny timelike q.
        return max(x, 0.) if math.isfinite(x) and x >= -1e-10 else None

    out = dict(W=None, Q2=None, abs_t=None, inelasticity=None)
    e, proton = unique(11, 4), unique(2212, 4)
    k, p = p4(e), p4(proton)
    kp = p4(unique(11, 1, e)) if e is not None else None
    pp = p4(unique(2212, 1, proton)) if proton is not None else None
    if p is not None and pp is not None:
        transfer = difference(p, pp)
        out["abs_t"] = nonnegative(-_dot(transfer, transfer))
    if k is not None and kp is not None:
        q = difference(k, kp)
        out["Q2"] = nonnegative(-_dot(q, q))
        if p is not None and out["Q2"] is not None:
            wvec = _sum4((p, q))
            w2 = nonnegative(_dot(wvec, wvec))
            if w2 is not None:
                out["W"] = math.sqrt(w2)
            pk = _dot(p, k)
            if pk > 0:
                out["inelasticity"] = _dot(p, q) / pk
    return out
