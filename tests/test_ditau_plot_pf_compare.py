from extensions.ditau.plot_pf_compare import VARIANTS, plot_rows


def test_uses_vector_error_difference_and_paired_uncertainty():
    def metrics(n, start):
        variants = {key: {"paired_vs_efzero": {"mean_delta": start+i, "se_mean_delta": .027}}
                    for i, (key, *_) in enumerate(VARIANTS)}
        return {"paired_events": n, "vector_error_GeV": variants,
                "magnitude_error_GeV": {"an unrelated observable": 16}}
    data = {"all_channels": metrics(23, -.1), "channels": {"eh": metrics(9, .2)}}
    rows = plot_rows(data)
    assert rows[0] == ("All", 23, [(-.1, .027), (.9, .027)])
    assert rows[1] == ("ee", 0, [(None, None), (None, None)])
    assert rows[4] == ("eh", 9, [(.2, .027), (1.2, .027)])
