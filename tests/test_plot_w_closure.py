"""The closure figure shows both the independent and matched-template comparisons."""
import numpy as np
import pytest

from analysis.scripts.background.plot_w_closure import render


def test_w_closure_plot(tmp_path):
    payload = dict(mass_edges_GeV=np.linspace(8., 12., 81), data_expected=[4.] * 80,
                   fit_total=[4.] * 80, fit_bh=[3.] * 80, fit_1s=[.4] * 80,
                   window_GeV=[9.3013, 9.6193], reference_pb=161.0, naive_pb=650.,
                   fit_pb=32., profile_interval_pb=[0., 100.], matched_fit_pb=161.,
                   matched_interval_pb=[81., 246.], luminosity_fb_inv=2.5, w_range_GeV=[65, 100])
    dest = tmp_path / "comparison.png"
    render({"plot": payload}, dest)
    assert dest.read_bytes().startswith(b"\x89PNG")
    payload["profile_interval_pb"] = [33., 100.]
    with pytest.raises(ValueError, match="profile interval"):
        render({"plot": payload}, dest)
