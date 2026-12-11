"""Check the Yee reconstructed fit interval and EpIC weight provenance on small inputs."""
import numpy as np
import pytest
import uproot
import awkward as ak

from production.bh_template import EDGES, foam_weights, selection_bins


def test_reco_cuts_and_endpoint():
    args = (np.array([8., 12., 9., 9., 9., 9., np.nan]),
            np.array([20., 70., 71., 19., 30., 30., 30.]),
            np.array([18., 18., 18., 18., 20., 18., 18.]),
            np.array([True, False, True, True, True, True, True]))
    tagged = selection_bins(*args, "9x130", "proton-tagged")
    inclusive = selection_bins(*args, "9x130", "inclusive")
    assert tagged.tolist() == [0, -1, -1, -1, -1, 40, -1]
    assert inclusive.tolist() == [0, len(EDGES) - 2, -1, -1, -1, 40, -1]
    assert selection_bins(*args, "9x275-hiacc", "inclusive")[2] == 40


def weighted_events(tmp_path, names, values):
    with uproot.recreate(tmp_path / "input.root") as out:
        out["events"] = {"GPStringKeys": ak.Array(names), "GPStringValues": ak.Array(values)}
    return uproot.open(tmp_path / "input.root")


def test_weight_is_named_per_event(tmp_path):
    with weighted_events(tmp_path, [["other", "GenCrossSection"], ["GenCrossSection", "other"]],
                         [[["irrelevant"], ["3.125 0 -1 -1"]], [["1 0 -1 -1"], ["2.7"]]]) as root:
        assert foam_weights(root["events"]).tolist() == [3.125, 1.]


@pytest.mark.parametrize("keys,values", [
    (["other"], [["1 0 -1 -1"]]),
    (["GenCrossSection", "GenCrossSection"], [["1 0 -1 -1"], ["2 0 -1 -1"]]),
    (["GenCrossSection"], [["nan 0 -1 -1"]]),
    (["GenCrossSection"], [["1"]]),
])
def test_fail_on_unusable_physics_weights(tmp_path, keys, values):
    with weighted_events(tmp_path, [keys], [values]) as root, pytest.raises(ValueError):
        foam_weights(root["events"])


def test_central_pair_requires_scattered_electron():
    from pathlib import Path
    root = pytest.importorskip("ROOT")
    header = Path(__file__).resolve().parents[1] / "production/bh_reconstruction.hxx"
    assert root.gInterpreter.Declare(f'#include "{header}"')
    assert root.gInterpreter.Declare("""
    bool test_bh_yee_pair() {
        const YeeBH::Row<float> x{4.75f, -4.75f}, zero{0.f, 0.f}, q{1.f,-1.f}, empty{};
        const YeeBH::Row<float> tagXY{0.001f}, tagZ{-4.f};
        const std::vector<double> e{4.75,4.75};
        const YeeBH::Momenta tracks{x,zero,zero}, noTag{empty,empty,empty}, tag{tagXY,tagXY,tagZ};
        const auto withTag = YeeBH::Reconstruct(130., tracks, q, e, tag);
        const auto withoutTag = YeeBH::Reconstruct(130., tracks, q, e, noTag);
        const auto failedID = YeeBH::Reconstruct(130., tracks, q, {4.75,0.}, tag);
        return withTag.valid && std::abs(withTag.mass - 9.5) < 1.e-6 &&
            withTag.epz > 16.2 && withTag.epz < 19.8 && withTag.w >= 20. && withTag.w <= 70. &&
            !withoutTag.valid && !failedID.valid;
    }
    """)
    assert root.test_bh_yee_pair()


def test_chunk_identity_uses_run_header(tmp_path):
    from production.bh_template import verify_chunk_identity
    from inputs.list_bh_files import file_urls
    url = file_urls("9x275-hiacc", "hminus")[7]
    sample = "ab_9x275_ddvcs_ee_bhonly_hminus_hiacc"
    keys = ["outputFile", "numberOfEvents", "inputFiles", "skipNEvents"]
    vals = [[f"/stage/{sample}.0007.edm4hep.root"], ["1000"],
            [f"['/generator/{sample}.hepmc3.tree.root']"], ["7000"]]
    with uproot.recreate(tmp_path / "sim.root") as out:
        out["runs"] = {"GPStringKeys": ak.Array([keys]), "GPStringValues": ak.Array([vals])}
    with uproot.open(tmp_path / "sim.root") as root:
        verify_chunk_identity(root["runs"], url, 1000)
        for incorrect in (url.replace("hiacc", "hidiv"), url.replace("0007", "0008")):
            with pytest.raises(ValueError, match="disagrees"):
                verify_chunk_identity(root["runs"], incorrect, 1000)
