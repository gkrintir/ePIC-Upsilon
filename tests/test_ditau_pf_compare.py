import numpy as np
import pytest

from extensions.ditau.pf_compare import differences, metrics, paired, select_rows


def test_replace_neutrals_keeps_sign_and_both_tags():
    z=(3,0,0,3)
    e=(1,0,0,1)
    h=(4,0,0,4)
    a=dict(status="ok",efzero_neutral_p4=z,alpha_ecal_neutral_p4=e,alpha_neutral_p4=h)
    vs=differences((1,0,0,2),(3,0,4,5),a)
    assert vs==((2,2),(0,0),(3,3))
    # Equal magnitudes with opposite azimuths fail the vector test.
    reversed=differences((1,0,0,2),(-1,0,4,5),a)
    assert reversed[0]==(2,0)
    with pytest.raises(ValueError):
        differences(None,(1,0,4,5),a)


def test_equal_samples_and_paired_uncertainty():
    zero=np.array([3.,0.,2.])
    stats=paired(zero,zero+[1.,2.,3.])
    assert stats["mean_delta"]==2.
    assert stats["se_mean_delta"]==pytest.approx(1/np.sqrt(3))
    assert (stats["improved"],stats["same_within_1e_9"],stats["worsened"])==(0,0,3)
    assert paired([1.],[4.])["se_mean_delta"] is None
    summary=metrics([[(3,1),(2,1),(1,1)],[(1,0),(2,1),(0,1)]])
    assert summary["paired_events"]==2
    assert summary["vector_error_GeV"]["pfalpha_ecal_hcal_proxy"]["paired_vs_efzero"]["improved"]==2
    assert metrics([])["magnitude_error_GeV"]["efzero"]["mean"] is None


def test_pilot_chunk_selects_all_runs():
    selection=select_rows("exclusive-Upsilon1S-Ditau",[0,50])
    assert len(selection)==20
    for bad in ([],[-1],[100],[0,0]):
        with pytest.raises(ValueError):
            select_rows("exclusive-Upsilon1S-Ditau",bad)


def test_both_legs_and_antineutrons_count_as_neutral_hadrons():
    from extensions.ditau.pf_compare import neutral_hadron_group
    t = dict(status="ok", tau_minus={"visible_pdg_counts":{"22":1}},
             tau_plus={"visible_pdg_counts":{"-2112":1}})
    assert neutral_hadron_group(t) == "present"
    t["tau_plus"]["visible_pdg_counts"] = {"310":1}
    assert neutral_hadron_group(t) == "absent"
    t["tau_minus"]["visible_pdg_counts"] = {"130":1}
    assert neutral_hadron_group(t) == "present"


def test_aggregate_receipts_cover_all_public_tagged_entries():
    from pathlib import Path
    import json
    from extensions.ditau.pf_compare import VARIANTS, public_receipts
    from extensions.ditau.samples import SAMPLES
    pilot = Path(__file__).parents[1] / "extensions" / "ditau" / "pilot"
    for filename, chunk in (("pf_comparison.json",0), ("pf_comparison_holdout.json",50)):
        saved = json.loads((pilot/filename).read_text())
        assert saved["source_chunks"] == [chunk]
        assert set(saved["samples"]) == set(SAMPLES)
        for sample,data in saved["samples"].items():
            n = data["counts"]["paired"]
            selected = select_rows(sample,[chunk])
            assert sum(public_receipts()[r["url"]][1] for r in selected) == data["counts"]["events"]
            assert len(selected) == data["files"] == 10
            assert n == data["all_channels"]["paired_events"]
            for key in ("neutral_hadron", "channels", "remnant_hit_sharing"):
                assert sum(g["paired_events"] for g in data[key].values()) == n
            m = data["all_channels"]["vector_error_GeV"]
            for variant in VARIANTS[1:]:
                delta = m[variant]["paired_vs_efzero"]
                assert delta["mean_delta"] == pytest.approx(m[variant]["mean"]-m["efzero"]["mean"])
                assert n == delta["improved"] + delta["worsened"] + delta["same_within_1e_9"]
