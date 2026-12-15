"""Checks on the original production indices used for independent BH templates."""
import json
from pathlib import Path

import pytest

from analysis.scripts.background.project_bh import MASS_EDGES
from analysis.scripts.background.w_split import check_disjoint_streams
from inputs.list_bh_files import file_urls, sample_name


def write_stream(directory, prefix, indices, full_urls=False):
    paths = []
    for helicity, ids in zip(("hminus", "hplus"), indices):
        urls = file_urls("9x275-hiacc", helicity)
        chunks = [{"file": urls[i] if full_urls else Path(urls[i]).name, "n_generated": 1000,
                   "generated_sumw": 100., "generated_sumw2": 10.} for i in ids]
        template = {"setting": "9x275-hiacc", "helicity": helicity, "selection": "proton-tagged",
                    "sample": sample_name("9x275-hiacc", helicity), "chunks": chunks,
                    "n_generated": 1000 * len(ids), "generated_sumw": 100. * len(ids),
                    "generated_sumw2": 10. * len(ids), "counts": [0] * (len(MASS_EDGES) - 1),
                    "w_range_GeV": [20, 100], "sigma_epz_range_GeV": [16.2, 19.8],
                    "mass_edges_GeV": MASS_EDGES.tolist(),
                    "w_mass": {"w_edges_GeV": [20, 50, 55, 60, 65, 100],
                               "mass_edges_GeV": MASS_EDGES[::2].tolist(),
                               "one_s_window": {"mass_center_GeV": 9.4603, "mass_halfwidth_GeV": 0.159}}}
        path = directory / f"{prefix}_{helicity}.json"
        path.write_text(json.dumps(template))
        paths.append(path)
    return paths


def test_independence_is_by_original_chunk_and_helicity(tmp_path):
    cal = write_stream(tmp_path, "train", ([0, 19], [20]), full_urls=True)
    val = write_stream(tmp_path, "heldout", ([20, 39], [0]))
    summary = check_disjoint_streams(cal, list(reversed(val)))
    assert summary["hminus"]["calibration"] == {
        "n_chunks": 2, "min_chunk_id": 0, "max_chunk_id": 19, "n_generated": 2000}
    assert summary["hminus"]["validation"]["min_chunk_id"] == 20
    assert summary["hplus"]["validation"]["n_generated"] == 1000
    val = write_stream(tmp_path, "alias", ([19, 22], [0]))
    with pytest.raises(ValueError, match="overlap"):
        check_disjoint_streams(cal, val)


def test_cut_and_helicity_mismatch_are_rejected(tmp_path):
    cal = write_stream(tmp_path, "train", ([0], [0]))
    val = write_stream(tmp_path, "heldout", ([20], [20]))
    with pytest.raises(ValueError, match="Duplicate"):
        check_disjoint_streams(cal, [val[0]] * 2)
    for path in val:
        data = json.loads(path.read_text())
        data["w_mass"]["one_s_window"]["mass_halfwidth_GeV"] = .10
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="differ"):
        check_disjoint_streams(cal, val)
