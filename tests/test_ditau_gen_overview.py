from collections import Counter
import json

import numpy as np
import pytest

from extensions.ditau import gen_overview as overview


def sample():
    c = Counter(events=16, channel_unclassified=0)
    for key, count in zip(("ee","emu","mumu","eh","muh","hh"), (1,2,1,4,4,4)):
        c["channel_"+key]=count
    for sign in ("minus","plus"):
        for key,count in zip(("e","mu","h"),(4,4,8)):
            c["tau_"+sign+"_"+key]=count
    return c


def test_complete_multinomial_and_uncertainty():
    r=overview.branching(sample())
    assert [r["modes"][s]["fraction"] for s in overview.MODES] == [.25,.25,.5]
    assert r["fitted_independent_flavours"]["statistic"] == 0.
    assert r["fitted_independent_flavours"]["df"] == 3
    assert r["fixed_pdg"]["df"] == 5
    assert r["modes"]["e"]["event_cluster_se"] == pytest.approx(np.sqrt(.25*.75/(2*15)))
    assert r["modes"]["h"]["z_including_reference"] is None


def test_incomplete_corrupted_or_reused_census(tmp_path):
    c = sample()
    for bad in ({"channel_unclassified":1},{"events":100},{"tau_plus_mu":0}):
        with pytest.raises(ValueError):
            overview.branching(dict(c,**bad))
    p = tmp_path/"one.json"
    p.write_text(json.dumps({"sample":"test","all_published_runs":True,"sources_scanned":1,"counts":c}))
    assert overview.compare([p])["samples"]["one.json"]["events"] == 16
    with pytest.raises(ValueError,match="duplicated"):
        overview.compare([p,p])
