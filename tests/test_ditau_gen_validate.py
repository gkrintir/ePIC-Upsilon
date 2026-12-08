import json
import gzip
from pathlib import Path

import numpy as np
import pytest

from extensions.ditau import gen_validate as audit, samples


def test_statistics_exact_and_undefined():
    s=audit.Statistics()
    s.add([0.,2.,4.,6.],1,np.random.default_rng(1))
    r=s.result()
    assert r["n"] == 4 and r["median"] == 3 and r["exact_zero"] == 1
    assert r["mean"] == 3 and r["missing_events"] == 1
    assert audit.Statistics().result()["median"] is None
    with pytest.raises(ValueError):
        s.add([np.nan],0,np.random.default_rng(2))


def test_bounded_sample_preserves_extrema_and_counts():
    s=audit.Statistics(cap=7)
    for i in range(10):
        s.add(range(i*10,(i+1)*10),i,np.random.default_rng(i))
    r=s.result()
    assert (r["n"],r["min"],r["max"],r["mean"],r["quantile_entries"]) == (100,0,99,49.5,7)
    assert r["missing_events"] == 45


def test_generator_only_pipeline_keeps_a_failed_event(tmp_path, monkeypatch):
    def fake(url, step_size):
        yield dict(entry=0,particles=[],headon_particles=None,header=None,
                   frame_check=dict(headon=None,delta=None,same_particle_content=None))
    monkeypatch.setattr(audit.gen_reader,"iter_gen_events",fake)
    sample=next(iter(samples.SAMPLES))
    r=audit.summarize(samples.select(sample,limit=1))
    assert r["n_events"] == 1 and r["n_files"] == 1
    assert r["classification_counts"]["unclassified"] == 1
    assert r["header_counts"]["missing"] == r["frame"]["counts"]["missing_headon"] == 1
    assert r["metrics"]["mass_tautau_GeV"]["n"] == 0
    data=dict(samples={sample:r})
    audit.save_audit(data,tmp_path)
    assert json.load(gzip.open(tmp_path/"gen_validation"/"audit.json.gz"))["samples"][sample]["n_events"] == 1


def test_worst_preserves_event_address():
    store = {}
    for i in range(5):
        audit.keep_worst(store,"closure",i,dict(file="input",entry=i),2)
    assert [v["entry"] for v in store["closure"]] == [4,3]
