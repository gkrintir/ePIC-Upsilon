"""Unit tests for 26.12.1 Upsilon -> tau+tau- background steering cards and pilot parsers."""
from pathlib import Path
import tempfile

import pytest

from production.ditau_pilots.catalog import (
    BEAM_CONFIGS,
    CARDS_ROOT,
    DEFAULT_FULL_SIMRECO_PILOT_IDS,
    EXISTING_UPSILON_EE_SAMPLES,
    get_pilot_samples,
    materialize_cards,
    upsilon_ee_chunk_url,
)
from production.ditau_pilots.run_pilot import (
    parse_cepgen_cross_section_pb,
    parse_estarlight_cross_section_pb,
)


def test_materialized_cards_are_up_to_date():
    with tempfile.TemporaryDirectory() as tmp:
        tmp_root = Path(tmp)
        generated = materialize_cards(cards_root=tmp_root)
        assert len(generated) == 39
        for gen_path in generated:
            rel = gen_path.relative_to(tmp_root)
            repo_path = CARDS_ROOT / rel
            assert repo_path.is_file(), f"Missing committed steering card: {repo_path}"
            assert repo_path.read_text(encoding="utf-8") == gen_path.read_text(encoding="utf-8"), (
                f"Card {rel} differs from deterministic catalog template"
            )


def test_catalog_covers_all_requested_categories_and_settings():
    samples = get_pilot_samples()
    by_id = {s["id"]: s for s in samples}
    assert len(by_id) == len(samples)

    categories = {s["category"] for s in samples}
    assert categories == {
        "direct_dilepton",
        "two_photon_continuum",
        "exclusive_vm",
        "multipion_photoproduction",
        "low_q2_dis",
    }

    for pid in DEFAULT_FULL_SIMRECO_PILOT_IDS:
        assert pid in by_id
        assert by_id[pid]["setting"] in BEAM_CONFIGS

    # Verify all five exclusive vector mesons + multi-pion + low-Q2 DIS + Upsilon(1S,2S,3S)->mumu + gg->ditau are in default pilots
    pilot_prefixes = {pid.split("_9x")[0] for pid in DEFAULT_FULL_SIMRECO_PILOT_IDS}
    for required in (
        "Upsilon1S_mumu",
        "Upsilon2S_mumu",
        "Upsilon3S_mumu",
        "gg_ditau_continuum",
        "rho0_pipi",
        "omega_incl",
        "phi_incl",
        "Jpsi_mumu",
        "Jpsi_incl",
        "psi2S_incl",
        "diffractive_multipion",
        "photoprod_multipion",
        "lowQ2_DIS",
    ):
        assert required in pilot_prefixes


def test_existing_upsilon_ee_catalog_matches_reference_cross_sections():
    assert len(EXISTING_UPSILON_EE_SAMPLES) == 9
    assert EXISTING_UPSILON_EE_SAMPLES["Upsilon1S_ee_9x275-hiacc"]["visible_sigma_pb"] == pytest.approx(0.210136)
    assert EXISTING_UPSILON_EE_SAMPLES["Upsilon2S_ee_9x275-hiacc"]["visible_sigma_pb"] == pytest.approx(0.053133)
    assert EXISTING_UPSILON_EE_SAMPLES["Upsilon3S_ee_9x275-hiacc"]["visible_sigma_pb"] == pytest.approx(0.042969)
    assert EXISTING_UPSILON_EE_SAMPLES["Upsilon1S_ee_9x130"]["visible_sigma_pb"] == pytest.approx(0.119685)
    url = upsilon_ee_chunk_url("Upsilon1S_ee_9x275-hiacc", chunk=0, protocol="https")
    assert url.endswith(
        "upsilon-1M/exclusive-Upsilon1S-hiacc/FILE/"
        "estarlight-1.0_exclusive-Upsilon1S-hiacc_10x275_q2_0to0.01_run000/"
        "plain/RECO_RNTUPLE/"
        "estarlight-1.0_exclusive-Upsilon1S-hiacc_10x275_q2_0to0.01_run000.0000.eicrecon.edm4eic.root"
    )


def test_cross_section_parsers():
    slight_sample = (
        " Using fixed Q2 range 0.000 < Q2 < 1.000\n"
        " Total cross section: 8.829 picob.\n"
        " The cross section of the generated sample is 218.965 femtob.\n"
    )
    assert parse_estarlight_cross_section_pb(slight_sample, inclusive_total=False) == pytest.approx(0.218965)
    assert parse_estarlight_cross_section_pb(slight_sample, inclusive_total=True) == pytest.approx(8.829)

    with tempfile.NamedTemporaryFile("w", suffix=".hepmc", delete=False) as handle:
        handle.write("HepMC::Version 3.03.00\nE 0 2 5\nC 4.521000e+01 1.230000e-01\n")
        tmp_hepmc = Path(handle.name)
    try:
        xs, err = parse_cepgen_cross_section_pb("", tmp_hepmc)
        assert xs == pytest.approx(45.21)
        assert err == pytest.approx(0.123)
    finally:
        tmp_hepmc.unlink()


def test_committed_pilot_validation_summary():
    import json
    from production.ditau_pilots.validate_pilots import DEFAULT_SUMMARY_JSON

    assert DEFAULT_SUMMARY_JSON.is_file(), f"Missing validation summary: {DEFAULT_SUMMARY_JSON}"
    data = json.loads(DEFAULT_SUMMARY_JSON.read_text(encoding="utf-8"))
    assert data["software_release"] == "26.12.1-stable"
    assert "RNTuple" in data["output_backend"]

    pilots = {r["id"]: r for r in data["pilots_26_12_1"]}
    assert len(pilots) == 49
    for sid, rec in pilots.items():
        assert rec["cross_section_pb"] > 0.0, f"Non-positive cross section for {sid}"
        ev = rec["evgen_audit"]
        assert ev["entries"] == 500
        assert ev["proton_xangle_mrad"] == pytest.approx(-25.0, abs=0.05)

    simreco_ids = {sid for sid, rec in pilots.items() if rec["simreco_completed"]}
    assert simreco_ids == set(DEFAULT_FULL_SIMRECO_PILOT_IDS)
    for sid in DEFAULT_FULL_SIMRECO_PILOT_IDS:
        rc = pilots[sid]["reco_26_12_1_audit"]
        assert rc["storage_backend"] == "rntuple"
        assert "epic-26.12.1" in rc["compact_xml"]
        assert rc["counts"]["events"] == 20

    assert set(data["existing_26_12_0_upsilon_ee_feedin"].keys()) == set(EXISTING_UPSILON_EE_SAMPLES.keys())
    assert data["reference_signal_26_12_1_ditau"]["counts"]["events"] == 1000


def test_committed_validation_plots_exist():
    from production.ditau_pilots.plot_pilots import DEFAULT_DOCS_PLOT_DIR, PROCESS_GROUPS

    png_magic = b"\x89PNG\r\n\x1a\n"
    for overview_name in (
        "overview_cross_sections_and_cutflow.png",
        "overview_upsilon_dilepton_feedin.png",
        "overview_gg_ditau_continuum.png",
        "overview_hadronic_photoprod_dis.png",
    ):
        p = DEFAULT_DOCS_PLOT_DIR / overview_name
        assert p.is_file(), f"Missing overview figure: {p}"
        assert p.read_bytes()[:8] == png_magic

    assert len(PROCESS_GROUPS) == 17
    covered_ids = set()
    for proc_key, _title, sids in PROCESS_GROUPS:
        p = DEFAULT_DOCS_PLOT_DIR / "processes" / f"{proc_key}.png"
        assert p.is_file(), f"Missing per-process validation figure: {p}"
        assert p.read_bytes()[:8] == png_magic
        covered_ids.update(sids)

    assert covered_ids == {s["id"] for s in get_pilot_samples()}
