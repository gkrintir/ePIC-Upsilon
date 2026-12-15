#!/usr/bin/env python3
"""Measure the overlap of the two electron assignments in each public EpIC BH RECO file."""
import argparse
import json
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from production.bh_template import foam_weights


def dot(a, b):
    return a[:, 0] * b[:, 0] - np.sum(a[:, 1:] * b[:, 1:], axis=1)


def in_generator_range(e_in, p_in, p_out, scattered, negative, positive):
    """Apply the high-mass BH card to one assignment, before detector selection."""
    pair = negative + positive
    mass2 = dot(pair, pair)
    q = e_in - scattered
    q2 = -dot(q, q)
    p_dot_q = dot(p_in, q)
    y = p_dot_q / dot(p_in, e_in)
    xb = q2 / (2 * p_dot_q)
    delta = p_out - p_in
    abs_t = -dot(delta, delta)
    # In the pair rest frame thetaL is the angle of the negative lepton to the recoil proton.
    rest_energies = [dot(v, pair) / np.sqrt(mass2) for v in (negative, p_out)]
    el, ep = rest_energies
    momentum_product = np.sqrt((el**2 - dot(negative, negative)) * (ep**2 - dot(p_out, p_out)))
    cos_theta = (el * ep - dot(negative, p_out)) / momentum_product
    return ((64.0 <= mass2) & (mass2 <= 196.0) & (0.0 <= q2) & (q2 <= 10.0)
            & (0.0001 <= abs_t) & (abs_t <= 2.0) & (0.0 <= y) & (y <= 1.0)
            & (0.0 <= xb) & (xb <= 1.0)
            & (np.cos(3.110177) <= cos_theta) & (cos_theta <= np.cos(0.031416)))


def inspect(path):
    with uproot.open(path) as source:
        events = source['events']
        name = 'MCParticlesHeadOnFrameNoBeamFX'
        mc = events[name]
        pdg = ak.to_numpy(mc['PDG'].array())
        status = ak.to_numpy(mc['generatorStatus'].array())
        begin = ak.to_numpy(mc['parents_begin'].array()).astype(int)
        end = ak.to_numpy(mc['parents_end'].array()).astype(int)
        indices = ak.to_numpy(events[f'_{name}_parents']['index'].array())
        first = np.take_along_axis(indices, np.where(end > begin, begin, 0), axis=1)
        parent = np.take_along_axis(pdg, first, axis=1)
        momentum = mc['momentum'].array()
        p = np.stack([ak.to_numpy(momentum[axis]) for axis in 'xyz'], axis=2).astype(float)
        mass = ak.to_numpy(mc['mass'].array())
        four = np.concatenate([np.sqrt(np.sum(p**2, axis=2) + mass**2)[:, :, None], p], axis=2)
        weights = foam_weights(events)

    def particle(code, gen_status, parent_code=None):
        mask = (pdg == code) & (status == gen_status)
        if parent_code is not None:
            mask &= (end == begin + 1) & (parent == parent_code)
        if not np.all(mask.sum(axis=1) == 1):
            raise ValueError(f'{path}: ambiguous or missing particle with PDG {code}, '
                             f'status {gen_status}, parent {parent_code}')
        return four[mask]

    beams_and_recoil = (particle(11, 4), particle(2212, 4), particle(2212, 1))
    scattered, negative, positive = (particle(11, 1, 11), particle(11, 1, 22), particle(-11, 1, 22))
    nominal = in_generator_range(*beams_and_recoil, scattered, negative, positive)
    both = nominal & in_generator_range(*beams_and_recoil, negative, scattered, positive)
    sumw = float(weights[nominal].sum())
    sumw_both = float(weights[both].sum())
    return dict(file=str(path), events=len(weights), nominal=int(nominal.sum()), both=int(both.sum()),
                sumw_nominal=sumw, sumw_both=sumw_both,
                weighted_overlap=(sumw_both / sumw if sumw else None))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('files', nargs='+', help='Public BH RECO files (local paths or uproot URLs)')
    print(json.dumps([inspect(path) for path in parser.parse_args().files], indent=2))
