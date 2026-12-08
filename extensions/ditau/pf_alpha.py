"""Read PFAlpha candidate relations from the 26.12 ditau production.

There is no persisted global PFAlpha particle collection in these files. For
the neutral-remnant study, keep the usual measured charges and beam tags and
replace only the EFZero neutral sum. For a linked remnant with energy E, use
(E * unit(cluster position), E) in the lab, with the nominal IP as origin.
No neutral species, mass, direction fit or energy correction is supplied by
this hypothesis. Read reconstructed information only.
"""
from collections import Counter
from math import fsum, hypot, isfinite

import awkward as ak
import uproot

from .reader import NEUTRAL, _id_map

# Corresponds to the three CaloRemnantCombiner registrations in EICrecon.
REGIONS = {
    "EndcapN": ("EcalEndcapN", "HcalEndcapN"),
    "Barrel": ("EcalBarrel", "HcalBarrel"),
    "EndcapP": ("EcalEndcapP", "LFHCAL", "HcalEndcapPInsert"),
}
REMNANTS = {c + "RemnantClusters": r for r, cs in REGIONS.items() for c in cs}


def _four_sum(particles):
    return tuple(fsum(p[i] for p in particles) for i in range(4))


def _massless(cluster):
    energy = cluster["energy"]
    xyz = tuple(cluster["position"][k] for k in "xyz")
    if not isfinite(energy) or energy < 0 or not all(map(isfinite, xyz)):
        return None
    if energy == 0:
        return (0., 0., 0., 0.)
    radius = hypot(*xyz)
    if not radius:
        return None
    return tuple(energy * (x / radius) for x in xyz) + (energy,)


def _ranges(objects, links, prefix):
    """Require a disjoint and exhaustive PODIO relation buffer."""
    pos = 0
    for obj in objects:
        first, last = obj[prefix + "_begin"], obj[prefix + "_end"]
        if first != pos or not first <= last <= len(links):
            raise ValueError("Invalid PFAlpha PODIO relation offsets: " + prefix)
        yield links[first:last]
        pos = last
    if pos != len(links):
        raise ValueError("Unused PFAlpha PODIO relation entries: " + prefix)


def _nonzero_p4(p):
    return any(x != 0 for x in (p["energy"], *(p["momentum"][k] for k in "xyz")))


def _event(neutral, charged, remnant_links, remnants, hit_links, names, efzero, entry):
    used = set()
    all_hits = set()
    counts = Counter()
    ecal, hcal = [], []
    issues = set()
    for region, objects in charged.items():
        counts["n_alpha_charged"] += len(objects)
        counts["n_native_charged_nonzero_p4"] += sum(map(_nonzero_p4, objects))
        counts["n_native_charged_nonzero_pdg"] += sum(p["PDG"] != 0 for p in objects)
    for region, objects in neutral.items():
        counts["n_alpha_neutral"] += len(objects)
        counts["n_native_neutral_nonzero_p4"] += sum(map(_nonzero_p4, objects))
        counts["n_native_neutral_nonzero_pdg"] += sum(p["PDG"] != 0 for p in objects)
        for links in _ranges(objects, remnant_links[region], "clusters"):
            kinds = set()
            if not links:
                counts["n_empty_neutral_candidates"] += 1
                issues.add("empty_neutral_candidate")
            for link in links:
                cid, i = link["collectionID"], link["index"]
                coll = names.get(cid)
                if REMNANTS.get(coll) != region or not 0 <= i < len(remnants[coll]):
                    raise ValueError("PFAlpha relation refers to an unexpected remnant")
                key = (coll, i)
                if key in used:
                    counts["n_duplicate_remnant_links"] += 1
                    issues.add("duplicate_remnant_link")
                    continue
                used.add(key)
                part = _massless(remnants[coll][i])
                em = coll.startswith("Ecal")
                kinds.add("ecal" if em else "hcal")
                counts["n_ecal_links" if em else "n_hcal_links"] += 1
                if part is None:
                    counts["n_invalid_remnants"] += 1
                    issues.add("invalid_remnant")
                else:
                    (ecal if em else hcal).append(part)
            if kinds:
                counts["n_" + ("mixed" if len(kinds) == 2 else kinds.pop() + "_only") + "_candidates"] += 1
    for coll, objects in remnants.items():
        for i, links in enumerate(_ranges(objects, hit_links[coll], "hits")):
            if (coll, i) not in used:
                counts["n_unreferenced_remnants"] += 1
                issues.add("unreferenced_remnant")
                continue
            # Different cluster IDs can share underlying hits (e.g. splitting).
            # Count this independently of repeated *cluster* references. We
            # do not reinterpret a cluster's energy via its raw hit list.
            keys = {(h["collectionID"], h["index"]) for h in links}
            if any(cid not in names or index < 0 for cid, index in keys):
                raise ValueError("Unresolved PFAlpha calorimeter-hit ObjectID")
            shared = len(keys & all_hits)
            counts["n_shared_hit_references"] += shared
            counts["n_remnants_with_previously_used_hits"] += bool(shared)
            all_hits.update(keys)
    counts["events_with_shared_hits"] = int(counts["n_shared_hit_references"] > 0)
    zero = []
    for p in efzero:
        if p["charge"] != 0:
            continue
        v = tuple(p["momentum"][k] for k in "xyz") + (p["energy"],)
        if not all(map(isfinite, v)) or v[3] < 0:
            issues.add("invalid_efzero_neutral")
        zero.append(v)
    return dict(entry=entry, counts=dict(counts), status=",".join(sorted(issues)) if issues else "ok",
                efzero_neutral_p4=None if "invalid_efzero_neutral" in issues else _four_sum(zero),
                alpha_neutral_p4=None if issues else _four_sum(ecal + hcal),
                alpha_ecal_neutral_p4=None if issues else _four_sum(ecal))


def read_events(path, step_size=250):
    """Yield one row per entry, in ROOT order. Four-vector order is px,py,pz,E (GeV)."""
    if not isinstance(step_size, int) or step_size < 1:
        raise ValueError("step_size must be a positive event count")
    options = {"client_kwargs": {"trust_env": True}} if str(path).startswith("https://") else {}
    with uproot.open(path, object_cache=None, array_cache=None, **options) as root:
        t = root["events"]
        names = _id_map(root)
        collections = set(t.keys(recursive=False))
        if "ReconstructedParticlesAlpha" in collections:
            raise ValueError("A global PFAlpha particle collection is present; check its native definition")
        expected = {NEUTRAL, *REMNANTS}
        for region in REGIONS:
            expected.update(region + c + "CandidateParticlesAlpha" for c in ("Charged", "Neutral"))
        if expected - collections:
            raise ValueError("Missing required collection(s): " + ", ".join(sorted(expected - collections)))
        for lo in range(0, t.num_entries, step_size):
            hi = min(t.num_entries, lo + step_size)

            def read(prefix, fields):
                return ak.zip({k: t[prefix+"."+k].array(entry_start=lo, entry_stop=hi)
                               for k in fields}, depth_limit=2).to_list()

            pfields = ("energy", "momentum", "PDG")
            rfields = ("collectionID", "index")
            neutral = {r: read(r+"NeutralCandidateParticlesAlpha", (*pfields, "clusters_begin", "clusters_end"))
                       for r in REGIONS}
            charged = {r: read(r+"ChargedCandidateParticlesAlpha", pfields) for r in REGIONS}
            links = {r: read("_"+r+"NeutralCandidateParticlesAlpha_clusters", rfields) for r in REGIONS}
            rem = {c: read(c, ("energy", "position", "hits_begin", "hits_end")) for c in REMNANTS}
            hits = {c: read("_"+c+"_hits", rfields) for c in REMNANTS}
            efzero = read(NEUTRAL, ("energy", "momentum", "charge"))
            for i in range(hi-lo):
                args = ({k: v[i] for k,v in d.items()} for d in (neutral, charged, links, rem, hits))
                yield _event(*args, names, efzero[i], lo+i)
