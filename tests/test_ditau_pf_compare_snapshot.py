"""Check that the public EFZero and remnant comparisons describe common event samples."""
import json
from pathlib import Path

import pytest

from extensions.ditau.pf_compare import CHANNELS

PILOT = Path(__file__).resolve().parents[1] / "extensions" / "ditau" / "pilot"


@pytest.mark.parametrize("name,chunk", [("pf_comparison",0), ("pf_comparison_holdout",50)])
def test_paired_results_account_for_all_events(name, chunk):
    r = json.loads((PILOT / (name + ".json")).read_text())
    assert r["source_chunks"] == [chunk] and len(r["samples"]) == 3
    for s in r["samples"].values():
        a = s["all_channels"]
        n = s["counts"]["paired"]
        assert s["files"] == 10 and s["counts"]["events"] == 10000
        assert n == a["paired_events"] == s["counts"]["efzero_and_truth"]
        for key in ("channels","neutral_hadron","remnant_hit_sharing"):
            assert sum(z["paired_events"] for z in s[key].values()) == n
        assert set(s["channels"]) == set(CHANNELS) - {"unresolved"}
        for metric in ("vector_error_GeV","magnitude_error_GeV"):
            m = a[metric]
            for method in ("pfalpha_ecal_proxy","pfalpha_ecal_hcal_proxy"):
                d = m[method]["paired_vs_efzero"]
                assert d["improved"] + d["same_within_1e_9"] + d["worsened"] == n
                assert m[method]["mean"] - m["efzero"]["mean"] == pytest.approx(d["mean_delta"])
