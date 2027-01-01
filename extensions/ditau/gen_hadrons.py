"""Count selected charge-conjugate tau hadronic modes in original HepMC3 files."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import uproot

PDG_SOURCE = (
    "https://pdg.lbl.gov/2026/reviews/rpp2026-rev-tau-branching-fractions.pdf#page=4"
)
# Table 58.1, constrained-fit central values and uncertainties expressed as fractions.
PDG = {
    "pi": (0.1082, 0.0005),
    "K": (0.00697, 0.00010),
    "pi_pi0": (0.2549, 0.0009),
    "pi_2pi0": (0.0926, 0.0010),
    "three_pi": (0.0899, 0.0005),
}
PATTERNS = {
    (-211,): "pi",
    (-321,): "K",
    (-211, 111): "pi_pi0",
    (-211, 111, 111): "pi_2pi0",
    (-211, -211, 211): "three_pi",
}
# Preserve the parent identity at this analysis boundary. Subdecays of eta/omega
# and neutral kaons can otherwise imitate a pion-only state, including via photons.
STOP = {11, 13, 12, 14, 16, 22, 111, 211, 321, 130, 310, 311, 221, 223}
SELF = {22, 111, 130, 310, 221, 223}


def classify(tau, pid, children, stop=STOP):
    sign = 1 if pid[tau] == 15 else -1
    contents = []
    direct_photons = 0
    visited = set()
    todo = [(j, True) for j in children[tau]]
    while todo:
        j, direct = todo.pop()
        if j in visited:
            raise ValueError("Shared or cyclic tau descendants")
        visited.add(j)
        code = pid[j]
        if code == 22 and direct:
            direct_photons += 1
            continue
        if abs(code) in stop or not children[j]:
            contents.append(code if abs(code) in SELF else sign * code)
        else:
            todo.extend((k, False) for k in children[j])
    if contents.count(16) != 1:
        return "unclassified", direct_photons
    contents.remove(16)
    key = tuple(sorted(contents))
    if key in PATTERNS:
        return PATTERNS[key], direct_photons
    if key in ((-12, 11), (-14, 13)):
        return ("e" if 11 in key else "mu"), direct_photons
    return "other", direct_photons


def scan(path):
    by_charge = {"minus": Counter(), "plus": Counter()}
    extra = Counter()
    crossfeed = Counter()
    multiplicities = {k: [0, 0, 0] for k in PDG}
    events = 0
    with uproot.open(path, array_cache=None) as f:
        t = f["hepmc3_tree"]
        for first in range(0, t.num_entries, 5000):

            def read(field):
                return (
                    t[field]
                    .array(
                        entry_start=first, entry_stop=min(first + 5000, t.num_entries)
                    )
                    .to_list()
                )

            for pid, status, a, b in zip(
                *(
                    read(k)
                    for k in ("particles.pid", "particles.status", "links1", "links2")
                ),
                strict=True
            ):
                outgoing = defaultdict(list)
                ends = {}
                for i, j in zip(a, b, strict=True):
                    if i > 0 and j < 0 and i <= len(pid) and i - 1 not in ends:
                        ends[i - 1] = j
                    elif i < 0 and 0 < j <= len(pid):
                        outgoing[i].append(j - 1)
                    else:
                        raise ValueError("Invalid HepMC relation")
                children = [outgoing.get(ends.get(i), ()) for i in range(len(pid))]
                found = []
                for code, charge in ((15, "minus"), (-15, "plus")):
                    taus = [
                        i
                        for i, (p, s) in enumerate(zip(pid, status, strict=True))
                        if p == code and s == 2
                    ]
                    if len(taus) != 1:
                        raise ValueError("Expected one tau of each charge")
                    name, photons = classify(taus[0], pid, children)
                    by_charge[charge][name] += 1
                    found.append(name)
                    if photons:
                        extra[name] += 1
                    if name == "other":
                        for label, expand in (
                            ("neutral_kaon", {130, 310, 311}),
                            ("omega_eta", {223, 221}),
                        ):
                            loose, _ = classify(taus[0], pid, children, STOP - expand)
                            if loose in PDG:
                                crossfeed[label + "_into_" + loose] += 1
                for mode in PDG:
                    multiplicities[mode][found.count(mode)] += 1
                events += 1
    return dict(
        events=events,
        modes_by_charge=by_charge,
        included_legs_with_direct_photons=extra,
        extra_legs_after_expanding_excluded_parents=crossfeed,
        event_multiplicities_0_1_2=multiplicities,
    )


def combined(files):
    result = dict(files=len(files), events=sum(f["events"] for f in files))
    result["modes_by_charge"] = {
        q: dict(sum((Counter(f["modes_by_charge"][q]) for f in files), Counter()))
        for q in ("minus", "plus")
    }
    for name in (
        "included_legs_with_direct_photons",
        "extra_legs_after_expanding_excluded_parents",
    ):
        result[name] = dict(sum((Counter(f[name]) for f in files), Counter()))
    result["event_multiplicities_0_1_2"] = {
        k: [sum(f["event_multiplicities_0_1_2"][k][i] for f in files) for i in range(3)]
        for k in PDG
    }
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("beam130", "hiacc", "hidiv"):
        p.add_argument("--" + name, type=Path, nargs="+")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    by_sample = {
        k: getattr(a, k) for k in ("beam130", "hiacc", "hidiv") if getattr(a, k)
    }
    paths = [p.resolve() for fs in by_sample.values() for p in fs]
    if not paths or a.jobs < 1 or len(set(paths)) != len(paths):
        p.error("Pass distinct sources for at least one optics, and positive jobs")
    with ProcessPoolExecutor(a.jobs) as pool:
        samples = {
            name: combined(list(pool.map(scan, fs))) for name, fs in by_sample.items()
        }
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(
        json.dumps(
            dict(samples=samples, pdg=PDG, pdg_source=PDG_SOURCE),
            sort_keys=True,
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
