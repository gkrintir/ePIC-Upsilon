"""Read the SLIGHT PODIO RNTuples in bounded event chunks with uproot.

All momenta are in GeV, in the detector lab frame. Particle identities in
`charged` and `neutral` are reconstruction-level hypotheses. No MC association
is consulted for them. Reading a corrupt required field or relation is fatal.
"""
from math import hypot, isfinite

import awkward as ak
import uproot


MC = "MCParticles"
CHARGED = "ReconstructedChargedParticles"
NEUTRAL = "ReconstructedNeutralParticlesZero"
TAGGER = "TaggerTrackerReconstructedParticles"
FORWARD = ("ForwardRomanPotRecLabFrameParticles", "ForwardOffMRecLabFrameParticles")


def _id_map(file):
    metadata = file["podio_metadata"]
    group = "events___CollectionTypeInfo."
    names = metadata[group + "name"].array(entry_stop=1)[0].to_list()
    ids = metadata[group + "collectionID"].array(entry_stop=1)[0].to_list()
    mapping = dict(zip(ids, names, strict=True))
    if len(mapping) != len(names) or MC not in mapping.values():
        raise ValueError("Invalid PODIO event collection table")
    return mapping


def _generator(field, start, stop, mc_id):
    def read(name):
        return field[name].array(entry_start=start, entry_stop=stop)

    status = read(MC + ".generatorStatus")
    keep = status != 0  # cut simulator secondaries before expanding to Python
    values = {
        "source_index": ak.local_index(status)[keep],
        "status": status[keep],
        **{k: read(MC + "." + name)[keep] for k, name in (
            ("pdg", "PDG"), ("charge", "charge"), ("mass", "mass"),
            ("p", "momentum"), ("begin", "parents_begin"), ("end", "parents_end"),
        )},
    }
    particles = ak.zip(values, depth_limit=2).to_list()
    # A typical event has O(10) generator particles and O(1000) simulated
    # secondaries. Only materialise the part of the links used by the former.
    last = ak.fill_none(ak.max(values["end"], axis=1), 0)
    idx = read("_MCParticles_parents.index")
    ids = read("_MCParticles_parents.collectionID")
    if ak.any(ak.num(idx, axis=1) != ak.num(ids, axis=1)):
        raise ValueError("Inconsistent PODIO parent ObjectID arrays")
    needed = ak.local_index(idx) < last[:, None]
    return [_remap(event, indices, targets, mc_id) for event, indices, targets in
            zip(particles, idx[needed].to_list(), ids[needed].to_list(), strict=True)]


def _remap(event, indices, targets, mc_id):
    mapping = {p["source_index"]: i for i, p in enumerate(event)}
    for p in event:
        a, b = p.pop("begin"), p.pop("end")
        if not (0 <= a <= b <= len(indices)):
            raise ValueError("Invalid MCParticles parent offsets")
        parents = []
        for j in range(a, b):
            if targets[j] != mc_id or indices[j] not in mapping:
                raise ValueError("Generator particle references a foreign or non-generator parent")
            parents.append(mapping[indices[j]])
        p["parents"] = parents
        p.update({"p" + c: v for c, v in p.pop("p").items() if c in "xyz"})
    return event


def _objects(read, collection):
    fields = {k: read(collection + "." + name) for k, name in (
        ("pdg", "PDG"), ("charge", "charge"), ("p", "momentum"),
        ("mass", "mass"), ("energy", "energy"),
    )}
    result = ak.zip(fields, depth_limit=2).to_list()
    for event in result:
        for p in event:
            p.update({"p" + c: v for c, v in p.pop("p").items() if c in "xyz"})
    return result


def _tagged(protons, beam):
    if beam is None or protons is None:
        return None
    return [p for p in protons if p["pdg"] == 2212 and isfinite(p["energy"])
            and p["energy"] > 0.5 * beam and isfinite(hypot(p["px"], p["py"], p["pz"]))
            and hypot(p["px"], p["py"], p["pz"]) > 0]


def iter_events(url, step_size=1000, *, proton_beam_energy=None, calo=False):
    """Yield one dict per events entry, preserving the source order and denominator.

    `particles` contains generator entries and their remapped `parents`
    indices. Each also retains the original `source_index`. `charged` follows
    ReconstructedChargedParticles order. `neutral` contains track-unmatched PF
    EM clusters given a photon hypothesis by the EICrecon EFZero producer
    (ReconstructedNeutralParticlesZero). `tagger_electrons` and `recoil_protons` are detector candidate
    lists. Missing optional collections give None. Both lab-frame RP/OMD
    collections and nominal proton_beam_energy are required for a tag decision.
    """
    if not isinstance(step_size, int) or step_size <= 0:
        raise ValueError("step_size must be a positive event count")
    if proton_beam_energy is not None and not (isfinite(proton_beam_energy) and proton_beam_energy > 0):
        raise ValueError("proton_beam_energy must be positive and finite")
    if calo:
        from . import calo as calo_io
    # aiohttp otherwise ignores HTTPS_PROXY in environments where the JLab
    # HTTPS door is reachable only through an HTTP(S) proxy. The direct
    # file and XRootD readers do not accept these HTTP-specific options.
    options = {"client_kwargs": {"trust_env": True}} if str(url).startswith("https://") else {}
    with uproot.open(url, object_cache=None, array_cache=None, **options) as root:
        events = root["events"]
        if "RNTuple" not in events.classname:
            raise ValueError("Expected a PODIO events RNTuple")
        names = _id_map(root)
        mc_id = next(i for i, name in names.items() if name == MC)
        collections = set(events.keys(recursive=False))
        have_forward = all(c in collections for c in FORWARD)
        cmap = calo_io.collection_map(root) if calo else None
        for start in range(0, events.num_entries, step_size):
            stop = min(start + step_size, events.num_entries)

            def read(field):
                return events[field].array(entry_start=start, entry_stop=stop)

            truth = _generator(events, start, stop, mc_id)
            charged = _objects(read, CHARGED)
            # EICrecon EFZero removes clusters matched to tracks in reco space.
            # ReconstructedParticles uses a different, truth-assisted matcher.
            neutral = _objects(read, NEUTRAL)
            taggers = _objects(read, TAGGER) if TAGGER in collections else None
            fwd = [_objects(read, c) for c in FORWARD] if have_forward and proton_beam_energy else None
            deposits = calo_io.chunk(events, start, stop, cmap) if calo else None
            for j in range(stop - start):
                tracks = charged[j]
                electrons = ([p for p in taggers[j] if p["pdg"] == 11 and p["pz"] < 0]
                             if taggers is not None else None)
                tagger_keys = {(p["pdg"], p["px"], p["py"], p["pz"]) for p in electrons or []}
                for p in tracks:
                    p["is_tagger_electron"] = (p["pdg"], p["px"], p["py"], p["pz"]) in tagger_keys
                if calo:
                    for p, (ecal, hcal) in zip(tracks, deposits[j], strict=True):
                        p.update(ecal=ecal, hcal=hcal)
                protons = _tagged([p for collection in fwd for p in collection[j]]
                                  if fwd is not None else None, proton_beam_energy)
                yield {
                    "entry": start + j, "particles": truth[j], "charged": tracks,
                    "neutral": [p for p in neutral[j] if p["charge"] == 0],
                    "tagger_electrons": electrons, "recoil_protons": protons,
                    "proton_tag": None if protons is None else bool(protons),
                }
