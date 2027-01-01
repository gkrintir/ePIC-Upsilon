"""HepMC graph signs, inherited positions and the independent ee control."""

import awkward as ak
import numpy as np
import pytest

from extensions.ditau import gen_source as gen


def test_explicit_decay_and_inherited_position():
    # Incoming particle 1 enters v1, tau 2 crosses to v2, pion 3 leaves v2.
    begin, end, incoming = gen.graph(3, 2, [1, -1, 2, -2], [-1, 2, -2, 3])
    assert begin == {2: -1, 3: -2}
    assert end == {1: -1, 2: -2}
    assert sorted(incoming[end[2]]) == [2]
    pv = (3.0, 2.0, 1.0, 4.0)
    no = (0.0, 0.0, 0.0, 0.0)
    dv = (3.0, 2.0, 2.0, 5.0)
    assert gen.position(begin[2], [no, no], pv, incoming, begin) == pv
    assert gen.position(end[2], [no, no], pv, incoming, begin) == pv
    assert gen.position(end[2], [no, dv], pv, incoming, begin) == dv


@pytest.mark.parametrize(
    "left,right",
    [
        ([0], [1]),
        ([1], [1]),
        ([-3], [1]),
        ([4], [-1]),
        ([-1, -2], [2, 2]),
        ([2, 2], [-1, -2]),
        ([1, 2], [-1]),
    ],
)
def test_graph_invalid(left, right):
    with pytest.raises(ValueError):
        gen.graph(3, 2, left, right)


def test_inheritance_rejects_cycles():
    with pytest.raises(ValueError, match="cycle"):
        gen.position(
            -1, [(0.0, 0.0, 0.0, 0.0)], (0.0, 0.0, 0.0, 0.0), {-1: [1]}, {1: -1}
        )


class Branch:
    def __init__(self, array):
        self.data = ak.Array(array)

    def array(self, entry_start=None, entry_stop=None):
        return self.data[entry_start:entry_stop]


def tree(pair_pdg, unit=1):
    # Put the energetic negative decay electron AFTER its parent vertex but
    # BEFORE the soft scattered electron in collection order.
    pid = [11, 2212, 22, pair_pdg, -pair_pdg, 11, 2212]
    status_pair = 2 if pair_pdg == 15 else 1
    st = [4, 4, 13, status_pair, status_pair, 1, 1]
    left = [1, -1, -1, 3, 2, -2, -2, -2]
    right = [-1, 3, 6, -2, -2, 4, 5, 7]
    t = {
        "particles.pid": Branch([pid]),
        "particles.status": Branch([st]),
        "links1": Branch([left]),
        "links2": Branch([right]),
        "momentum_unit": Branch([unit]),
        "event_number": Branch([71]),
    }
    for i, name in enumerate(gen.P4):
        t[name] = Branch([[0, 15, 2, 4, 5, 1, 12] if i == 0 else [0.0] * 7])
    return t


@pytest.mark.parametrize("species,ditau", [(11, False), (15, True)])
def test_control_uses_ancestry_instead_of_leading_e(species, ditau):
    ids, p = gen.hard_scatter(tree(species), 0, 1, ditau)
    assert list(ids) == [71]
    assert p["scattered_e"][0, 0] == 1 and p["recoil_p"][0, 0] == 12
    assert p["pair"][0, 0] == 9
    with pytest.raises(ValueError, match="topology"):
        gen.hard_scatter(tree(species), 0, 1, not ditau)
    with pytest.raises(ValueError, match="GeV"):
        gen.hard_scatter(tree(species, 0), 0, 1, ditau)


def explicit_upsilon_tree(*, extra_direct_tau=False, second_upsilon=False, decay_upsilon=True):
    # Order-A topology: V-1 (e -> gamma* e'), V-2 (gamma* p -> p' Upsilon(553)),
    # V-3 (Upsilon(553) -> tau- tau+), V-4 (tau- -> e- nu_tau bar_nu_e).
    pid = [11, 2212, 22, 11, 2212, 553, 15, -15, 11, 16, -12]
    st = [4, 4, 13, 1, 1, 2, 2, 2, 1, 1, 1]
    px = [0.0, -6.0, -1.0, 1.0, -4.0, -3.0, -1.2, -1.8, -0.9, -0.2, -0.1]
    left = [1, -1, -1, 3, 2, -2, -2]
    right = [-1, 3, 4, -2, -2, 5, 6]
    if decay_upsilon:
        left.extend([6, -3, -3, 7, -4, -4, -4])
        right.extend([-3, 7, 8, -4, 9, 10, 11])
    if extra_direct_tau:
        pid.append(15)
        st.append(2)
        px.append(-0.5)
        left.append(-2)
        right.append(len(pid))
    if second_upsilon:
        pid.append(553)
        st.append(2)
        px.append(-3.0)
        left.append(-2)
        right.append(len(pid))
    t = {
        "particles.pid": Branch([pid]),
        "particles.status": Branch([st]),
        "links1": Branch([left]),
        "links2": Branch([right]),
        "momentum_unit": Branch([1]),
        "event_number": Branch([42]),
    }
    for i, name in enumerate(gen.P4):
        t[name] = Branch([px if i == 0 else [10.0] * len(pid)])
    return t


def test_hard_scatter_traverses_explicit_553_and_rejects_malformed_variants(tmp_path):
    import uproot

    t_exp = explicit_upsilon_tree()
    ids, p = gen.hard_scatter(t_exp, 0, 1, direct_ditau=True)
    assert list(ids) == [42]
    assert p["scattered_e"][0, 0] == pytest.approx(1.0)
    assert p["recoil_p"][0, 0] == pytest.approx(-4.0)
    assert p["negative_leg"][0, 0] == pytest.approx(-1.2)
    assert p["pair"][0, 0] == pytest.approx(-3.0)

    # Wrong decay hypothesis and malformed explicit-553 graphs must fail cleanly.
    with pytest.raises(ValueError, match="topology"):
        gen.hard_scatter(t_exp, 0, 1, direct_ditau=False)
    for bad in (
        explicit_upsilon_tree(extra_direct_tau=True),
        explicit_upsilon_tree(second_upsilon=True),
        explicit_upsilon_tree(decay_upsilon=False),
    ):
        with pytest.raises(ValueError, match="topology"):
            gen.hard_scatter(bad, 0, 1, direct_ditau=True)

    # End-to-end compare_ee between an explicit-553 ditau ROOT tree and a direct ee control.
    tau_path = tmp_path / "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0.hepmc3.tree.root"
    ee_path = tmp_path / "ee_control.hepmc3.tree.root"
    p4_tau = [
        [0.0, -6.8, -0.2, 0.2, -6.0, -1.0, -0.4, -0.6],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, -1.5],
        [-9.0, 275.0, -2.0, -7.0, 267.0, 6.0, 3.0, 3.0],
        [9.0, 275.086, 2.01, 7.003, 267.069, 11.2, 5.6, 5.6],
    ]
    p4_ee = [
        [0.0, -6.8, -0.2, 0.2, -6.0, -0.6, -0.4],
        [0.0, 0.0, 0.0, 0.0, 0.0, -1.5, 1.5],
        [-9.0, 275.0, -2.0, -7.0, 267.0, 3.0, 3.0],
        [9.0, 275.086, 2.01, 7.003, 267.069, 5.6, 5.6],
    ]
    with uproot.recreate(tau_path) as ft:
        ft.mktree(
            "hepmc3_tree",
            {
                "particles.pid": ak.Array([
                    [11, 2212, 22, 11, 2212, 553, 15, -15],
                    [11, 2212, 22, 11, 2212, 15, -15],
                ]),
                "particles.status": ak.Array([
                    [4, 4, 13, 1, 1, 2, 2, 2],
                    [4, 4, 13, 1, 1, 2, 2],
                ]),
                "links1": ak.Array([
                    [1, -1, -1, 3, 2, -2, -2, 6, -3, -3],
                    [1, -1, -1, 3, 2, -2, -2, -2],
                ]),
                "links2": ak.Array([
                    [-1, 3, 4, -2, -2, 5, 6, -3, 7, 8],
                    [-1, 3, 4, -2, -2, 5, 6, 7],
                ]),
                "momentum_unit": ak.Array([1, 1]),
                "event_number": ak.Array([1, 2]),
                **{
                    name: ak.Array([vals, vals[:5] + vals[6:]])
                    for name, vals in zip(gen.P4, p4_tau, strict=True)
                },
            },
        )
    with uproot.recreate(ee_path) as fe:
        fe.mktree(
            "hepmc3_tree",
            {
                "particles.pid": ak.Array([[11, 2212, 22, 11, 2212, 11, -11]] * 2),
                "particles.status": ak.Array([[4, 4, 13, 1, 1, 1, 1]] * 2),
                "links1": ak.Array([[1, -1, -1, 3, 2, -2, -2, -2]] * 2),
                "links2": ak.Array([[-1, 3, 4, -2, -2, 5, 6, 7]] * 2),
                "momentum_unit": ak.Array([1, 1]),
                "event_number": ak.Array([1, 2]),
                **{name: ak.Array([vals, vals]) for name, vals in zip(gen.P4, p4_ee, strict=True)},
            },
        )
    res = gen.compare_ee(tau_path, ee_path)
    assert res["sample"] == "exclusive-Upsilon1S-hiacc-Ditau"
    assert res["counts"]["events"] == 2
    assert np.isfinite(res["decay_angle"]["paired_difference_sem"])
    for key in ("incoming_e", "incoming_p", "scattered_e", "recoil_p", "pair"):
        assert res["max_abs_p4_component_difference_GeV"][key] == pytest.approx(0.0, abs=1e-12)


def write_pair(src, edm, options):
    """Write small split-column HepMC and PODIO records; the matched block starts at 1."""
    import uproot

    pid = [553, 15, 11]
    sta = [2, 2, 1]

    def two(x):
        return ak.Array([x, x])

    fields = {
        "particles.pid": two(pid),
        "particles.status": two(sta),
        "links1": two([1, -1, 2, -2]),
        "links2": two([-1, 2, -2, 3]),
        "event_number": ak.Array([10, 11]),
        "momentum_unit": ak.Array([1, 1]),
        "length_unit": ak.Array([0, 0]),
    }
    for name in gen.P4:
        fields[name] = two([1.0, 1.0, 1.0] if name.endswith("4") else [0.0, 0.0, 0.0])
    for name in gen.V4:
        fields[name] = two([0.0, 0.5] if name.endswith("1") else [0.0, 0.0])
    for name in gen.X4:
        fields[name] = ak.Array([0.0, 0.0])
    with uproot.recreate(src) as f:
        f.mktree("hepmc3_tree", fields)

    def rec(pdg, status, first, last, begin_x, end_x):
        return dict(
            PDG=pdg,
            generatorStatus=status,
            parents_begin=first,
            parents_end=last,
            mass=1.0,
            time=0.0,
            momentum=dict(x=0.0, y=0.0, z=0.0),
            vertex=dict(x=begin_x, y=0.0, z=0.0),
            endpoint=dict(x=end_x, y=0.0, z=0.0),
        )

    # An interleaved detector secondary changes EDM indices without changing MC ancestry.
    parts = [
        rec(553, 2, 0, 0, 0.0, 0.0),
        rec(22, 0, 0, 0, 0.0, 0.0),
        rec(15, 2, 0, 1, 0.0, 0.5),
        rec(11, 1, 1, 2, 0.5, 0.5),
    ]
    cmd = (
        "npsim --inputFiles "
        + options.get("source", src.name)
        + " --skipNEvents 1 --numberOfEvents 1"
    )
    with uproot.recreate(edm) as f:
        f["runs"] = {
            "GPStringKeys": ak.Array([["CommandLine"]]),
            "GPStringValues": ak.Array([[[cmd]]]),
        }
        f["podio_metadata"] = {
            "events___CollectionTypeInfo": ak.Array(
                [[dict(collectionID=13, name="MCParticles")]]
            )
        }
        f["events"] = {
            "MCParticles": ak.Array([parts]),
            "_MCParticles_parents": ak.Array(
                [
                    [
                        dict(index=0, collectionID=13),
                        dict(index=options.get("parent", 2), collectionID=13),
                    ]
                ]
            ),
            "EventHeader": ak.Array([[dict(eventNumber=options.get("number", 11))]]),
        }


def test_source_edm_closure_on_real_root_columns(tmp_path):
    src, edm = tmp_path / "input.hepmc3.tree.root", tmp_path / "output.root"
    write_pair(src, edm, {})
    ans = gen.compare(src, edm)
    # The exported audit is aggregate-only, including when a momentum differs.
    assert set(ans) == {"counts", "max_abs"}
    assert ans["counts"]["events"] == 1
    assert ans["counts"]["tau_legs"] == ans["counts"]["hepmc_flight_over_1nm"] == 1
    assert ans["max_abs"]["edm_tau_flight_mm"] == 0.5
    assert ans["max_abs"]["decay_vertex_difference_mm"] == 0
    assert ans["counts"].get("parent_graph_mismatch", 0) == 0
    write_pair(src, edm, {"parent": 1})
    assert gen.compare(src, edm)["counts"]["parent_graph_mismatch"] == 1


@pytest.mark.parametrize(
    "opts,err",
    [({"number": 12}, "event number"), ({"source": "different.root"}, "basename")],
)
def test_source_edm_cannot_pair_wrong_inputs(tmp_path, opts, err):
    src, edm = tmp_path / "input.hepmc3.tree.root", tmp_path / "output.root"
    write_pair(src, edm, opts)
    with pytest.raises(ValueError, match=err):
        gen.compare(src, edm)


@pytest.mark.parametrize(
    "direction,expected",
    [((0.0, 0.0, 1.0), 1.0), ((1.0, 0.0, 0.0), 0.0), ((0.0, 0.0, -1.0), -1.0)],
)
def test_decay_angle_is_invariant_under_common_boost(direction, expected):
    def four(p):
        return np.array(p, dtype=float).reshape(4, 1)

    vectors = {
        "pair": four((0.0, 0.0, 0.0, 10.0)),
        "negative_leg": four((*direction, 2.0)),
        "incoming_e": four((0.0, 0.0, 3.0, 3.0)),
        "scattered_e": four((0.0, 0.0, 1.0, 1.0)),
    }
    assert gen.decay_cos(vectors)[0] == pytest.approx(expected)

    def boost_x(p):
        beta = 0.45
        gamma = 1.0 / np.sqrt(1 - beta**2)
        q = p.copy()
        q[0] = gamma * (p[0] + beta * p[3])
        q[3] = gamma * (p[3] + beta * p[0])
        return q

    assert gen.decay_cos({k: boost_x(p) for k, p in vectors.items()})[
        0
    ] == pytest.approx(expected)


def test_public_summary_keeps_only_optics_and_combines_paired_errors():
    name = "exclusive-Upsilon1S-Ditau"

    def part(count, maximum):
        return {
            "counts": {"events": count, "tau_legs": 2 * count},
            "max_abs": {"peak": maximum, "flight": 0.0},
        }

    batches = [
        {"sample": name, "blocks": [part(7, 3.0), part(4, 5.0)]},
        {"sample": name, "blocks": [part(10, 1.0)]},
    ]

    def c(values):
        v = np.array(values)
        mu, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
        return {
            "sample": name,
            "counts": {"events": len(values)},
            "max_abs_p4_component_difference_GeV": {"pair": 0.0},
            "decay_angle": {
                "cos_bin_edges": [-1, 1],
                "tau": {"mean_cos2": mu, "sem_cos2": se, "counts": [len(v)]},
                "e": {"mean_cos2": 0.0, "sem_cos2": 0.0, "counts": [len(v)]},
                "paired_difference_mean_cos2": mu,
                "paired_difference_sem": se,
            },
        }

    a = gen.public_summary(batches, [c([0.1, 0.2]), c([0.6, 0.5, 0.9])])
    assert set(a) == {"schema", "samples"}
    assert a["schema"] == 2 and set(a["samples"]) == {name}
    matched = a["samples"][name]["source_to_edm"]
    assert set(matched) == {"counts", "max_abs"}
    assert matched["counts"]["events"] == 21 and matched["counts"]["source_files"] == 2
    assert matched["max_abs"] == {"peak": 5.0, "flight": 0.0}
    control = a["samples"][name]["ee_control"]
    assert set(control) == {
        "counts",
        "decay_angle",
        "max_abs_p4_component_difference_GeV",
    }
    assert control["counts"]["events"] == 5
    angle = control["decay_angle"]
    whole = np.array([0.1, 0.2, 0.6, 0.5, 0.9])
    assert angle["tau"]["counts"] == [5]
    assert angle["paired_difference_mean_cos2"] == pytest.approx(whole.mean())
    assert angle["paired_difference_sem"] == pytest.approx(
        whole.std(ddof=1) / np.sqrt(5)
    )
