"""Source-only validation must not accidentally use a detector object."""

import awkward as ak
import numpy as np
import pytest

from extensions.ditau.gen_archive import Census, _roles, combine, identify


def row():
    # e+p -> e+p+τ⁻τ⁺, τ⁻ -> e⁻ anti-ν_e ν_τ and τ⁺ -> π⁺ anti-ν_τ.
    # The momenta here are deliberately simple and only test the book-keeping.
    pdg = [11, 2212, 11, 2212, 15, -15, 11, -12, 16, 211, -16]
    status = [4, 4, 1, 1, 2, 2, 1, 1, 1, 1, 1]
    # particle 1 -> vertex 1 -> outgoing electron, etc.
    edges = [
        (1, -1),
        (-1, 3),
        (2, -2),
        (-2, 4),
        (-2, 5),
        (-2, 6),
        (5, -3),
        (-3, 7),
        (-3, 8),
        (-3, 9),
        (6, -4),
        (-4, 10),
        (-4, 11),
    ]
    data = {
        k: ak.Array([v])
        for k, v in {
            "event_number": 12,
            "length_unit": 0,
            "momentum_unit": 1,
            "weights": [],
            "attribute_id": [],
            "links1": [a for a, _ in edges],
            "links2": [b for _, b in edges],
            "pid": pdg,
            "status": status,
        }.items()
    }
    for i in range(1, 5):
        data["v" + str(i)] = ak.Array([[0.0] * 4])
        data["e" + str(i)] = ak.Array([19.0])
        data["p" + str(i)] = ak.Array(
            [
                (
                    [0.0] * 11
                    if i != 4
                    else [3.0, 3.0, 1.0, 0.0, 3.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0]
                )
            ]
        )
    return data


def test_full_charge_flavour_graph_and_flight():
    a = Census()
    a.batch(row())
    assert a.counts["channel_eh"] == 1
    assert a.counts["tau_minus_e"] == 1 and a.counts["tau_plus_h"] == 1
    assert (
        a.counts["tau_direct_decay_above_1MeV"] == 0
        and a.counts["tau_decays_checked"] == 2
    )
    assert a.counts["events_with_nonzero_event_position"] == 1
    assert a.counts["taus_with_different_stored_vertex_four_positions"] == 0
    assert a.ranges["ep_minus_all_stable_maxabs_GeV"] == [0.0, 0.0]
    with pytest.raises(ValueError, match="duplicate event number"):
        a.batch(row())


def test_bad_flavour_and_conservation_survive_reporting():
    d = row()
    # Change anti-ν_e to ν_e and move the tau decay along x.
    d["pid"] = ak.Array([[11, 2212, 11, 2212, 15, -15, 11, 12, 16, 211, -16]])
    d["v1"] = ak.Array([[0.0, 0.0, 1.0, 0.0]])
    d["p4"] = ak.Array([[3.0, 3.0, 1.0, 0.0, 3.0, 2.0, 1.004, 1.0, 1.0, 1.0, 1.0]])
    a = Census()
    a.batch(d)
    assert a.counts["tau_minus_unclassified"] == a.counts["channel_unclassified"] == 1
    assert a.counts["taus_with_different_stored_vertex_four_positions"] == 1
    assert (
        a.counts["tau_direct_decay_above_1MeV"]
        == a.counts["ep_closure_above_1MeV"]
        == 1
    )
    assert a.flag_examples["tau_direct_decay_above_1MeV"] == [12]


def test_units_and_signed_endpoints():
    d = row()
    d["momentum_unit"] = ak.Array([0])
    with pytest.raises(ValueError, match="units|GEV"):
        Census().batch(d)

    def roles(a, b, n, v):
        return _roles(ak.Array(a), ak.Array(b), np.array(n), np.array(v))

    begin, end = roles([[1, -1], [1, -1]], [[-1, 2], [-1, 2]], [2, 2], [1, 1])
    assert begin.tolist() == [-1, 0, -1, 1]
    assert end.tolist() == [0, -1, 1, -1]
    with pytest.raises(ValueError, match="duplicate"):
        roles([[1, 1]], [[-1, -1]], [1], [1])
    with pytest.raises(ValueError, match="malformed"):
        roles([[1]], [[1]], [1], [1])
    with pytest.raises(ValueError, match="index"):
        roles([[2]], [[-1]], [1], [1])


def test_unambiguous_census():
    a = "eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0.hepmc3.tree.root"
    b = a.replace("_0.", "_1.")
    u = "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_2.hepmc3.tree.root"

    def receipt(name, n):
        return dict(file=name, counts={"events": n}, ranges={"X": [1, n]})

    out = combine([receipt(b, 2), receipt(a, 1)])
    assert out["counts"]["events"] == 3 and out["ranges"]["X"] == [1, 2]
    assert out["published_runs"] == 10 and not out["all_published_runs"]
    assert "files" not in out and a not in str(out) and b not in str(out)
    for bad in ([], [a, a], [a, u], [a.replace("_0.", "_50.")]):
        with pytest.raises(ValueError):
            identify(bad)


@pytest.mark.parametrize(
    "minus,plus,expected",
    [
        ("e", "e", "ee"),
        ("e", "mu", "emu"),
        ("h", "e", "eh"),
        ("mu", "mu", "mumu"),
        ("h", "mu", "muh"),
        ("h", "h", "hh"),
    ],
)
def test_all_inclusive_pairs(minus, plus, expected):
    d = row()
    # Give each signed decay three children. The hadronic mode receives a
    # physical charge combination plus photons, including its signed nu_tau.
    species = {"e": [11, -12, 16], "mu": [13, -14, 16], "h": [-211, 22, 16]}
    d["pid"] = ak.Array(
        [
            [11, 2212, 11, 2212, 15, -15]
            + species[minus]
            + [-q if q != 22 else 22 for q in species[plus]]
        ]
    )
    d["status"] = ak.Array([[4, 4, 1, 1, 2, 2] + [1] * 6])
    for k in ("p1", "p2", "p3", "p4"):
        d[k] = ak.Array([d[k][0].to_list() + [0.0]])
    d["links1"] = ak.Array([d["links1"][0].to_list() + [-4]])
    d["links2"] = ak.Array([d["links2"][0].to_list() + [12]])
    c = Census()
    c.batch(d)
    assert c.counts["channel_" + expected] == 1
    assert c.counts["tau_minus_" + minus] == 1 and c.counts["tau_plus_" + plus] == 1


def test_checked_archive_results_match_their_source_manifests():
    import json
    from pathlib import Path
    from extensions.ditau.gen_archive import ARCHIVES

    directory = (
        Path(__file__).resolve().parents[1] / "extensions" / "ditau" / "gen_validation"
    )
    paths = sorted(directory.glob("archive_9x*.json"))
    assert len(paths) == 3
    seen = set()
    for path in paths:
        r = json.loads(path.read_text())
        assert r["format"] == 2
        assert r["sources_scanned"] == r["published_runs"] == 10
        assert (
            r["all_published_runs"]
            and r["reference_archive"]["sha256"] == ARCHIVES[r["sample"]][1]
        )
        c = r["counts"]
        assert (
            c["events"]
            == sum(
                c["channel_" + k]
                for k in ("ee", "emu", "eh", "mumu", "muh", "hh", "unclassified")
            )
            == 1_000_000
        )
        assert c["taus"] == c["tau_decays_checked"] == 2 * c["events"]
        assert all(r["ranges"][k][0] <= r["ranges"][k][1] for k in r["ranges"])
        metadata = r["run_metadata"]
        assert (
            metadata["sources_with_run_weight_names"]
            == metadata["sources_with_generator_tool_names"]
            == 0
        )
        assert (
            metadata["sources_reporting_18_GeV_and_PDG_11_for_both_beams"]
            == r["sources_scanned"]
        )
        assert r["reference_archive"]["sha256"] not in seen
        seen.add(r["reference_archive"]["sha256"])
        assert ".hepmc3.tree.root" not in path.read_text()
        assert (
            not {"files", "event_number_range", "first_flagged_event_numbers"}
            & r.keys()
        )


def test_vertex_trace_reproduces_event_imbalance():
    from extensions.ditau.gen_archive_closure import trace

    d = row()
    # Introduce an energy error in a direct daughter. It must appear exactly
    # once in the full-event residual and in that tau's local vertex.
    d["p4"] = ak.Array([[3.0, 3.0, 1.0, 0.0, 3.0, 2.0, 1.004, 1.0, 1.0, 1.0, 1.0]])
    data = {
        **d,
        "particles.pid": d["pid"],
        "particles.status": d["status"],
        "vertices.status": ak.Array([[0, 0, 0, 0]]),
    }
    data.update({f"particles.momentum.m_v{i}": d[f"p{i}"] for i in range(1, 5)})

    class Column:
        def __init__(self, x):
            self.x = x

        def array(self, *, entry_start, entry_stop):
            return self.x[entry_start:entry_stop]

    t = {k: Column(x) for k, x in data.items()}
    r = trace(t, 0)
    # In this bookkeeping fixture, a primary vertex also has an energy offset.
    assert r["maxabs_GeV"] == pytest.approx(0.004)
    v = next(q for q in r["vertices"] if q["incoming_pdg"] == [15])
    assert v["residual_px_py_pz_E_GeV"] == pytest.approx([0.0, 0.0, 0.0, -0.004])


def test_checked_ep_outlier_coverage():
    import json
    from pathlib import Path

    directory = (
        Path(__file__).resolve().parents[1] / "extensions" / "ditau" / "gen_validation"
    )
    measured = json.loads((directory / "archive_ep_closure.json").read_text())
    for path in directory.glob("archive_9x*.json"):
        r = json.loads(path.read_text())
        flags = measured["samples"][r["sample"]]
        assert flags["rechecked_events"] == r["counts"]["ep_closure_above_1MeV"]
        assert flags["maxabs_ep_residual_GeV"] == pytest.approx(
            r["ranges"]["ep_minus_all_stable_maxabs_GeV"][1]
        )
        assert len(flags["contributing_vertices"]) == 2
        assert all(
            v["count"] == flags["rechecked_events"]
            for v in flags["contributing_vertices"]
        )


def test_closure_rejects_changed_or_missing_sources(monkeypatch, tmp_path):
    from extensions.ditau import gen_archive_closure as closure

    name = "eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0.hepmc3.tree.root"
    record = {
        "file": name,
        "counts": {"events": 1, "ep_closure_above_1MeV": 0},
        "ranges": {},
    }
    census = combine([record])
    with pytest.raises(ValueError, match="run count"):
        closure.verify(census, tmp_path)
    (tmp_path / name).touch()
    monkeypatch.setattr(closure, "scan_inputs", lambda paths, jobs: [record])
    assert closure.verify(census, tmp_path) == []
    modified = {**census, "counts": {**census["counts"], "events": 2}}
    with pytest.raises(ValueError, match="disagree"):
        closure.verify(modified, tmp_path)
