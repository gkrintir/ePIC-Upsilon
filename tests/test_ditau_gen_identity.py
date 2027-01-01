from extensions.ditau.gen_identity import COORDS, TOL, match_summary, signature


def test_match_across_rounding_boundary_and_report_unpaired():
    a = (1.0,) * len(COORDS)
    b = (1.0 + TOL * 0.6,) * len(COORDS)
    c = (a[0], 2.0) + a[2:]
    points = [
        ("one", 0, 0, 1, "g", a),
        ("two", 0, 0, 1, "g", b),
        ("one", 0, 1, 9, "g", a),
        ("two", 0, 0, 2, "other", a),
        ("two", 1, 0, 1, "g", c),
    ]
    result = {tuple(row["samples"]): row for row in match_summary(points)}
    assert result["one", "one"]["matching_pairs"] == 1
    assert result["one", "two"]["matching_pairs"] == 2
    assert result["one", "two"]["aligned_pairs"] == 1
    assert result["two", "two"]["matching_pairs"] == 0


def test_unresolved_event_never_yields_signature():
    assert signature([], dict.fromkeys(COORDS[:5], None)) is None


def test_public_receipt_allowlist_blocks_paths_and_individual_rows():
    import json
    from pathlib import Path
    from extensions.ditau.gen_identity import OPTICS, public_summary

    source = next(iter(OPTICS))
    secret = "PRIVATE_CANARY"
    meta = [
        dict(
            sample=source,
            events=1,
            usable_signatures=1,
            frame_counts={"both_frames": 1},
            max_abs_frame_delta={"W2_GeV2": 0.0, secret: [123]},
            simulator_rows_removed=0,
            production_run=secret,
            file=secret,
            examples=[secret],
            entry=secret,
        )
    ]
    compare = [
        dict(samples=[source, source], matching_pairs=0, examples=[[secret, 123, 456]])
    ]
    aligned = dict(
        aligned_checked=0,
        hard_kinematics_agree=0,
        graph_species_agree=0,
        full_signatures_agree=0,
        only_hiacc=0,
        only_hidiv=0,
        exceptions=[{secret: [42]}],
    )
    out = public_summary(meta, compare, compare, aligned)
    assert secret not in json.dumps(out)
    stored = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "extensions/ditau/pilot/gen_identity.json"
        ).read_text()
    )
    for summary in (out, stored):
        assert set(summary) == {"optics", "comparison_counts", "paired_optics_counts"}
        assert set(summary["optics"]) == set(OPTICS.values())
        for count in summary["optics"].values():
            assert set(count) == {
                "events",
                "usable_signatures",
                "events_with_both_frames",
                "matching_particle_content",
                "simulator_particles_removed",
                "maximum_frame_differences",
            }
            assert set(count["maximum_frame_differences"]) == set(COORDS[:5])
            assert all(
                isinstance(v, (int, float))
                for v in count["maximum_frame_differences"].values()
            )
            assert all(
                isinstance(v, int)
                for k, v in count.items()
                if k != "maximum_frame_differences"
            )
        assert set(summary["paired_optics_counts"]) == {
            "aligned_checked",
            "hard_kinematics_agree",
            "graph_species_agree",
            "full_signatures_agree",
            "only_hiacc",
            "only_hidiv",
        }
        assert all(isinstance(v, int) for v in summary["paired_optics_counts"].values())
        assert all(
            set(c) == {"hard_matches", "matches_including_decay"}
            and all(isinstance(v, int) for v in c.values())
            for c in summary["comparison_counts"].values()
        )


def test_parse_reco_name_accepts_legacy_and_rnt_suffixes():
    from extensions.ditau.gen_identity import _parse_reco_name

    assert _parse_reco_name(
        "exclusive-Upsilon1S-hiacc-Ditau/FILE/run_7/plain/RECO_RNTUPLE/"
        "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_7.0050.eicrecon.edm4eic.root"
    ) == (7, 50)
    assert _parse_reco_name(
        "exclusive-Upsilon1S-hiacc-Ditau/FILE/run_0/plain/RECO/"
        "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0.0099.eicrecon.edm4eic.rnt.root"
    ) == (0, 99)
    assert _parse_reco_name("eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0.hepmc3.tree.root") is None

