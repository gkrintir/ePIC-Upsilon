"""The generator plots retain tails, missing information, and physical reference area."""
import math
from pathlib import Path

import pytest

from extensions.ditau.gen_decays import DecayCheck
from extensions.ditau.gen_report import GenDistributions, render


def test_exp_reference_integrates_to_tau_count_including_rest_and_tail():
    d = GenDistributions()
    d.add("ee", {"flight_mm": [0., 3.], "expected_flight_mm": [0., 0.5],
                 "visible_mass_GeV": [12.]})
    x = d.result()
    h = x["histograms"]["flight_mm"]
    e = x["flight_reference_mm"]
    assert h["exact_zero"] == h["counts"][0] == h["overflow"] == 1
    assert sum(e["counts"]) + e["overflow"] == pytest.approx(2)
    assert e["overflow"] == pytest.approx(math.exp(-2.5/0.5))
    assert e["counts"][0] == pytest.approx(2-math.exp(-0.05/0.5))
    assert x["channel_spectra"]["ee"]["visible_mass_GeV"]["overflow"] == 1
    assert x["histograms"]["tau_stable_maxabs_GeV"]["empty_events"] == 1


def test_merge_and_missing_do_not_become_zero():
    a, b, together = (GenDistributions() for _ in range(3))
    for acc, chan, metrics in [(a,"muh",{"Q2_GeV2":[-.1], "expected_flight_mm":[3.]}),
                               (b,None,{"Q2_GeV2":[], "flight_mm":[0.]})]:
        acc.add(chan, metrics)
        together.add(chan, metrics)
    a.merge(b)
    assert a.result() == together.result()
    h = a.result()["histograms"]["Q2_GeV2"]
    assert h["underflow"] == h["empty_events"] == 1
    assert h["exact_zero"] == 0
    with pytest.raises(ValueError):
        b.add("hh", {"expected_flight_mm":[-0.01]})


def test_small_report_writes_four_nonempty_images(tmp_path):
    d = GenDistributions()
    d.add(None, {"flight_mm":[0.,0.], "expected_flight_mm":[0.2,0.3],
                 "tau_direct_maxabs_GeV":[1.e-4], "tau_stable_maxabs_GeV":[3.e-5],
                 "exclusive_maxabs_GeV":[2.e-3]})
    s = {"sample":"toy", "n_files":1,"n_events":1, "decays":DecayCheck().result(),
         "flag_counts":{}, "metrics":{}, "distributions":d.result()}
    # A private local audit can contain event-level traces. The public report ignores them.
    detail = {"file":"private_sentinel_no_publish.root", "entry":449921, "channel":"hh",
              "value":0.2, "cascades":[{"pdg":310,"daughter_pdgs":[211,-211],"maxabs_GeV":0.2}]}
    s.update(first_flagged=[detail], worst_events={"tau_stable_maxabs_GeV":[detail]})
    render({"toy":s}, tmp_path)
    md = (tmp_path/"GEN_VALIDATION.md").read_text()
    for filename in ("kinematics.png","closure_flight.png","decay_channels.png","leptonic.png"):
        f = Path("gen_validation", filename)
        assert str(f) in md
        assert (tmp_path/f).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    assert "2 / 2" in md
    assert "private_sentinel" not in md and "449921" not in md
    assert "flagged-event source identities" not in md and "Largest flagged event" not in md
