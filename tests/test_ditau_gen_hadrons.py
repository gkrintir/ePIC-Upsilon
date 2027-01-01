import pytest
from extensions.ditau.gen_hadrons import classify, STOP


@pytest.mark.parametrize("q", [1, -1])
def test_charge_conjugate_rho_to_pipi0_with_radiation(q):
    pid = [q * 15, q * 16, -q * 213, 22, -q * 211, 111, 22, 22]
    graph = [[1, 2, 3], [], [4, 5], [], [], [6, 7], [], []]
    assert classify(0, pid, graph) == ("pi_pi0", 1)


def test_ks_daughters_do_not_mimic_three_prompt_pions():
    pid = [15, 16, -211, 311, 310, 211, -211]
    edges = [[1, 2, 3], [], [], [4], [5, 6], [], []]
    assert classify(0, pid, edges) == ("other", 0)
    assert classify(0, pid, edges, STOP - {130, 310, 311}) == ("three_pi", 0)


def test_wrong_charge_neutrino_and_nonprimary_photon():
    assert classify(0, [-15, 16, 211], [[1, 2], [], []]) == ("unclassified", 0)
    assert classify(0, [15, 16, -213, -211, 22], [[1, 2], [], [3, 4], [], []]) == (
        "other",
        0,
    )
