import pytest

from extensions.ditau.verify_gen_cascade import compare_step, verify


def test_endpoint_and_start_are_independent_checks():
    # A massless pair with zero total px at the endpoint; start transverse
    # momentum differs deliberately. Unit masses make the E residual nontrivial.
    def p(pdg, mass, px, parents, i):
        return dict(
            pdg=pdg,
            mass=mass,
            px=px,
            py=0.0,
            pz=0.0,
            parents=parents,
            vertex=(0.0, 0.0, 0.0),
            endpoint=(0.0, 0.0, 10.0),
            source_index=i,
        )

    g = [
        p(310, 2.0, 0.1, [], 10),
        p(211, 0.0, 1.0, [0], 20),
        p(-211, 0.0, -1.0, [0], 30),
    ]
    receipt = compare_step(g, 0, {"x": 0.0, "y": 0.0, "z": 0.0})
    assert receipt["daughter_source_indices"] == [20, 30]
    assert receipt["daughters_minus_start"]["maxabs_GeV"] == pytest.approx(0.1)
    assert receipt["daughters_minus_endpoint"]["maxabs_GeV"] == pytest.approx(0.0)
    assert receipt["parent_flight_mm"] == 10.0


def test_empty_and_inconsistent_audits():
    d = dict(sample="synthetic", files=[], flag_counts={})
    assert verify(d)["flagged_events"] == 0
    with pytest.raises(ValueError):
        verify({**d, "flag_counts": {"tau_stable_nonclosure": 1}})


def test_public_original_comparison_across_two_decays_contains_only_counts():
    from extensions.ditau.verify_gen_cascade import _public_summary, _record_source

    summary = _public_summary()
    public_events = [{}, {}]
    for event, residual in zip(public_events, (1e-16, 1e-15)):
        _record_source(event, summary, residual)
    assert public_events == [{}, {}]
    assert summary == {
        "checked_decays": 2,
        "graph_matches": 2,
        "component_bound_GeV": 2e-15,
        "decays_below_component_bound": 2,
    }


def test_private_records_require_an_explicit_local_request():
    from extensions.ditau.verify_gen_cascade import _public_summary, _record_source

    summary, event = _public_summary(), {}
    _record_source(event, summary, 3e-15, private_record={"synthetic": True})
    assert event == {"paired_hepmc": {"synthetic": True}}
    assert summary["decays_below_component_bound"] == 0


def test_aggregate_reducer_never_copies_detailed_or_unknown_fields():
    from extensions.ditau.verify_gen_cascade import _public_sample, _accumulate

    summary = _public_sample({"files": [{"events": 2}]})
    # Two private records whose event mappings and four-vectors must not escape.
    for ms, me, flight, species in [
        (1.1, 0.01, 8.0, [211, -211]),
        (0.5, 0.04, 3.0, [111, 111]),
    ]:
        step = dict(
            parent_pdg=310,
            daughter_pdgs=species,
            parent_flight_mm=flight,
            daughters_minus_start={"maxabs_GeV": ms, "px_py_pz_E_GeV": [-111] * 4},
            daughters_minus_endpoint={"maxabs_GeV": me},
            entry=123,
            private_new_field="SECRET",
        )
        _accumulate(summary, step)
    assert summary == dict(
        events=2,
        flagged_events=0,
        flagged_legs=2,
        threshold_GeV=1e-4,
        parent_species_counts={"310": 2},
        daughter_species_counts={"211": 1, "-211": 1, "111": 2},
        max_start_residual_GeV=1.1,
        max_endpoint_residual_GeV=0.04,
        min_K0S_flight_mm=3.0,
        max_K0S_flight_mm=8.0,
    )
    audit = dict(sample="synthetic", files=[], flag_counts={})
    assert "local_event_details" not in verify(audit)
    assert verify(audit, private_details=True)["local_event_details"] == []


def test_committed_receipt_allows_only_aggregate_counts_and_extrema():
    import json
    from pathlib import Path

    pilot = (
        Path(__file__).resolve().parents[1]
        / "extensions/ditau/pilot/gen_cascades/endpoints.json"
    )
    pub = json.loads(pilot.read_text())
    assert set(pub) == {"samples"}
    assert len(pub["samples"]) == 3
    for obj in pub["samples"].values():
        assert set(obj) == {
            "events",
            "flagged_events",
            "flagged_legs",
            "threshold_GeV",
            "parent_species_counts",
            "daughter_species_counts",
            "max_start_residual_GeV",
            "max_endpoint_residual_GeV",
            "min_K0S_flight_mm",
            "max_K0S_flight_mm",
            "pre_geant_source_comparison",
        }
        for k, val in obj.items():
            if k in {"parent_species_counts", "daughter_species_counts"}:
                assert all(
                    str(int(code)) == code and type(count) is int
                    for code, count in val.items()
                )
            elif k == "pre_geant_source_comparison":
                assert set(val) == {
                    "checked_decays",
                    "graph_matches",
                    "component_bound_GeV",
                    "decays_below_component_bound",
                }
                assert all(type(n) in {float, int} for n in val.values())
            else:
                assert val is None or type(val) in {float, int}


def test_public_audit_without_per_file_flags_scans_every_listed_file(monkeypatch):
    from contextlib import contextmanager
    from types import SimpleNamespace
    from extensions.ditau import verify_gen_cascade as cascade

    seen = []

    @contextmanager
    def source(row, cache, stage):
        seen.append(row["url"])
        yield "local", None

    @contextmanager
    def opened(url):
        yield {"events": SimpleNamespace(num_entries=0)}

    monkeypatch.setattr(cascade, "source", source)
    monkeypatch.setattr(cascade.uproot, "open", opened)
    monkeypatch.setattr(
        cascade.gen_reader, "_table", lambda _: {cascade.gen_reader.LAB: 0}
    )
    files = [{"url": "synthetic-a", "events": 0}, {"url": "synthetic-b", "events": 0}]
    result = verify({"files": files, "flag_counts": {}})
    assert seen == ["synthetic-a", "synthetic-b"]
    assert result["flagged_events"] == 0
    with pytest.raises(ValueError, match="aggregate flagged count"):
        verify({"files": files, "flag_counts": {"tau_stable_nonclosure": 1}})


def test_flagged_batch_reads_endpoint_array_once_per_step(monkeypatch):
    from contextlib import contextmanager
    from types import SimpleNamespace
    import numpy as np
    from extensions.ditau import verify_gen_cascade as cascade

    endpoint_reads = []

    class EndpointBranch:
        def array(self, entry_start=0, entry_stop=None):
            endpoint_reads.append((entry_start, entry_stop))
            return [
                [SimpleNamespace(to_list=lambda: {"x": 0.0, "y": 0.0, "z": 0.0})]
                for _ in range(entry_start, entry_stop)
            ]

    class FakeEvents:
        num_entries = 3

        def __getitem__(self, key):
            assert key == "MCParticles.momentumAtEndpoint"
            return EndpointBranch()

    @contextmanager
    def fake_source(row, cache, stage):
        yield "local", None

    @contextmanager
    def fake_open(url):
        yield {"events": FakeEvents()}

    def fake_particle(pdg, mass, px, parents, idx):
        return dict(
            pdg=pdg,
            status=2 if abs(pdg) == 15 else 1,
            mass=mass,
            px=px,
            py=0.0,
            pz=0.0,
            parents=parents,
            vertex=(0.0, 0.0, 0.0),
            endpoint=(0.0, 0.0, 1.0),
            source_index=idx,
        )

    fake_gen = [
        [
            fake_particle(15, 1.77686, 0.2, [], 0),
            fake_particle(211, 0.13957, 1.0, [0], 1),
            fake_particle(16, 0.0, -1.0, [0], 2),
        ]
        for _ in range(3)
    ]

    def fake_inspect(particles):
        return dict(
            flags={"tau_stable_nonclosure"},
            channel="hh",
            legs=[
                dict(
                    charge=-1,
                    stable_maxabs_GeV=0.2,
                    worst_cascade={"parent_index": 0},
                )
            ],
        )

    monkeypatch.setattr(cascade, "source", fake_source)
    monkeypatch.setattr(cascade.uproot, "open", fake_open)
    monkeypatch.setattr(
        cascade.gen_reader, "_table", lambda _: {cascade.gen_reader.LAB: 0}
    )
    monkeypatch.setattr(
        cascade.gen_reader, "_frame", lambda read, lab, mc_id: (fake_gen, np.zeros(3))
    )
    monkeypatch.setattr(cascade.checks, "inspect_event", fake_inspect)

    out = verify(
        {
            "files": [{"url": "synthetic-orderA", "events": 3}],
            "flag_counts": {"tau_stable_nonclosure": 3},
        },
        step=500,
    )
    assert out["flagged_events"] == 3
    assert out["flagged_legs"] == 3
    assert endpoint_reads == [(0, 3)]

