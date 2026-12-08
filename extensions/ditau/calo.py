"""An exploratory muon-like hypothesis from detector track–cluster matches.

The stored charged PID has no muon category in the pilot. This separate profile
tests how far genuine muonic decays and pion fakes populate a low-deposit
selection. It is not a validated muon identifier.
"""
from collections import defaultdict
import math

# For each region, EICrecon publishes aligned track/cluster ObjectID arrays.
REGIONS = ("EcalBarrel", "EcalEndcapN", "EcalEndcapP",
           "HcalBarrel", "HcalEndcapN", "HcalEndcapPInsert", "LFHCAL")
PROFILE = dict(min_momentum_GeV=0.8, max_ecal_E_over_p=0.25, max_hcal_E_over_p=0.35)


def collection_map(root_file):
    records = root_file["podio_metadata"]["events___CollectionTypeInfo"].array()[0].to_list()
    return {r["collectionID"]: r["name"] for r in records}


def chunk(events, start, stop, cmap):
    """Sum unique linked cluster energies per charged track, separately for E/HCal.

    Require track and cluster object IDs including their collection IDs. Do
    not split a cluster shared by several tracks into invented energy deposits.
    """
    def col(key):
        return events[key].array(entry_start=start, entry_stop=stop).to_list()

    def refs(name):
        return [list(zip(i, c, strict=True))
                for i, c in zip(col(name + ".index"), col(name + ".collectionID"), strict=True)]

    tracks = refs("_ReconstructedChargedParticles_tracks")
    begins = col("ReconstructedChargedParticles.tracks_begin")
    ends = col("ReconstructedChargedParticles.tracks_end")
    links = []
    for region in REGIONS:
        name = "_" + region + "TrackClusterMatches_"
        ts, cs = refs(name + "track"), refs(name + "cluster")
        energies = {cid: col(cmap[cid] + ".energy")
                    for cid in {cid for bunch in cs for _, cid in bunch}}
        links.append((int(not region.startswith("Ecal")), ts, cs, energies))
    result = []
    for event, track_ids in enumerate(tracks):
        associations = defaultdict(set)
        deposits = {}
        for calorimeter, ts, cs, energies in links:
            for track, cluster in zip(ts[event], cs[event], strict=True):
                index, cid = cluster
                if not (0 <= index < len(energies[cid][event])):
                    raise ValueError("invalid linked calorimeter cluster index")
                associations[calorimeter, cluster].add(track)
                deposits[calorimeter, cluster] = energies[cid][event][index]
        energy = defaultdict(lambda: [None, None])
        shared = set()
        for (which, cluster), owners in associations.items():
            if len(owners) > 1:
                shared.update(owners)
                continue
            track = next(iter(owners))
            value = deposits[which, cluster]
            if not math.isfinite(value) or value < 0:
                shared.add(track)
                continue
            energy[track][which] = (energy[track][which] or 0.) + value
        bunch = []
        for first, last in zip(begins[event], ends[event], strict=True):
            if not 0 <= first <= last <= len(track_ids):
                raise ValueError("invalid charged-particle track link")
            track = track_ids[first] if last == first + 1 else None
            bunch.append(energy[track] if track is not None and track not in shared else [None, None])
        result.append(bunch)
    return result


def low_deposit(p):
    """Return a copy with an alternative PDG hypothesis when cuts pass.

    Require a positive matched hadronic deposit. No ECAL cluster match is
    interpreted as zero *matched* ECAL energy, not a measurement of zero.
    """
    em, had = p["ecal"], p["hcal"]
    momentum = math.hypot(p["px"], p["py"], p["pz"])
    if (abs(p["pdg"]) in (0, 211) and abs(p["charge"]) == 1 and had is not None
            and momentum >= PROFILE["min_momentum_GeV"]
            and 0 < had < PROFILE["max_hcal_E_over_p"] * momentum
            and (em is None or 0 <= em < PROFILE["max_ecal_E_over_p"] * momentum)):
        return {**p, "pdg": -13 if p["charge"] > 0 else 13, "mass": 0.1056583755}
    return p
