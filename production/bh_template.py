#!/usr/bin/env python3
"""Build the raw Yee-selected Bethe–Heitler mass template for one optics/helicity."""
import argparse
import ast
import json
import sys
import tempfile
from pathlib import Path
from urllib.request import urlopen
from shutil import copyfileobj

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from inputs.list_bh_files import FILES_PER_SAMPLE, HELICITIES, SETTINGS, file_urls, sample_name

EDGES = np.linspace(8., 12., 161)
ONE_S_MASS = 9.46030
ONE_S_HALF_WIDTH = 3 * 0.053
CALOS = ("EcalBarrel", "EcalEndcapN", "EcalEndcapP")
W_MAX = {"9x130": 70., "9x275-hiacc": 100., "9x275-hidiv": 100.}


def momentum(collection):
    return "YeeBH::Momenta{" + ", ".join(f"{collection}.momentum.{axis}" for axis in "xyz") + "}"


def calo(prefix, ids):
    match = "_" + prefix + "TrackClusterMatches"
    fields = [str(ids[prefix + "Clusters"]) + "u", prefix + "Clusters.energy"]
    for target in ("track", "cluster"):
        fields.extend(f"{match}_{target}.{field}" for field in ("collectionID", "index"))
    return "YeeBH::Calo{" + ", ".join(fields) + "}"


def verify_chunk_identity(runs, url, entries):
    """Require the simulation output, generator input and entry range for this catalogue URL."""
    keys = runs["GPStringKeys"].array().to_list()
    values = runs["GPStringValues"].array().to_list()
    if len(keys) != 1 or len(values) != 1 or len(keys[0]) != len(values[0]) or len(set(keys[0])) != len(keys[0]):
        raise ValueError("Expected one unambiguous simulation run metadata table")
    params = dict(zip(keys[0], values[0]))
    stem = url.rsplit("/", 1)[-1].removesuffix(".eicrecon.edm4eic.root")
    sample, index = stem.rsplit(".", 1)
    fields = ("inputFiles", "outputFile", "skipNEvents", "numberOfEvents")
    if any(len(params.get(k, [])) != 1 for k in fields):
        raise ValueError(f"Missing simulation provenance for {stem}")
    source_files = ast.literal_eval(params["inputFiles"][0])
    if (not isinstance(source_files, list) or len(source_files) != 1 or
            Path(source_files[0]).name != sample + ".hepmc3.tree.root" or
            Path(params["outputFile"][0]).name != stem + ".edm4hep.root" or
            int(params["skipNEvents"][0]) != int(index) * 1000 or
            int(params["numberOfEvents"][0]) != entries):
        raise ValueError(f"RECO run provenance disagrees with catalogue file {stem}")


def metadata_ids(root):
    tables = root["podio_metadata"]["events___CollectionTypeInfo"].array().to_list()
    if len(tables) != 1:
        raise ValueError("Expected one PODIO collection table per RECO chunk")
    ids = {r["name"]: r["collectionID"] for r in tables[0]}
    if len(ids) != len(tables[0]) or len(set(ids.values())) != len(ids):
        raise ValueError("Nonunique PODIO collection identifiers")
    return ids


def foam_weights(events):
    """Read the EpIC TFoam event weight serialized in HepMC's GenCrossSection slot."""
    keys = events["GPStringKeys"].array().to_list()
    values = events["GPStringValues"].array().to_list()
    weights = []
    if len(keys) != len(values):
        raise ValueError("Unequal generic parameter key/value entry counts")
    for entry, (names, params) in enumerate(zip(keys, values)):
        if len(names) != len(params) or names.count("GenCrossSection") != 1:
            raise ValueError(f"Missing or ambiguous GenCrossSection at RECO entry {entry}")
        record = params[names.index("GenCrossSection")]
        if len(record) != 1 or len(record[0].split()) != 4:
            raise ValueError(f"Malformed GenCrossSection at RECO entry {entry}")
        weights.append(float(record[0].split()[0]))
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (events.num_entries,) or not np.all(np.isfinite(weights) & (weights > 0.)):
        raise ValueError("Invalid EpIC weights or incomplete event sequence")
    return weights


def selection_bins(mass, w, epz, tagged, setting, selection):
    """Match the reconstructed cuts of plot_latest_sample_performance.selection_masks."""
    keep = ((mass >= EDGES[0]) & (mass <= EDGES[-1]) & (w >= 20.) &
            (w <= W_MAX[setting]) & (np.abs(epz - 18.) <= 1.8))
    if selection == "proton-tagged":
        keep &= tagged
    bins = np.searchsorted(EDGES, mass, side="right") - 1
    # numpy.histogram includes its final edge.
    return np.where(keep, np.minimum(bins, len(EDGES) - 2), -1)


def w_mass_moments(masses, w, weights, w_edges):
    """Per-file sufficient statistics for the broad mass fit and exact signal window."""
    mass_edges = EDGES[::2]
    nw, nm = len(w_edges) - 1, len(mass_edges) - 1
    wb = np.minimum(np.searchsorted(w_edges, w, side="right") - 1, nw - 1)
    mb = np.minimum(np.searchsorted(mass_edges, masses, side="right") - 1, nm - 1)
    if np.any(wb < 0) or np.any(mb < 0):
        raise ValueError("Accepted candidate falls outside the configured W or mass edges")
    wb_in_peak = np.abs(masses - ONE_S_MASS) <= ONE_S_HALF_WIDTH
    cell = wb * nm + mb
    grid, peak = {}, {}
    for key, weight in (("counts", None), ("sumw", weights), ("sumw2", weights**2)):
        grid[key] = np.bincount(cell, weights=weight, minlength=nw * nm).reshape(nw, nm).tolist()
        peak[key] = np.bincount(wb[wb_in_peak], weights=weight[wb_in_peak] if weight is not None else None,
                                minlength=nw).tolist()
    grid["one_s_window"] = peak
    return grid


def total_w_moments(chunks, w_edges):
    keys = ("counts", "sumw", "sumw2")
    grids = [c["w_mass"] for c in chunks]
    total = {k: np.sum([g[k] for g in grids], axis=0).tolist() for k in keys}
    peak = {k: np.sum([g["one_s_window"][k] for g in grids], axis=0).tolist() for k in keys}
    peak.update(mass_center_GeV=ONE_S_MASS, mass_halfwidth_GeV=ONE_S_HALF_WIDTH)
    total.update(w_edges_GeV=list(w_edges), mass_edges_GeV=EDGES[::2].tolist(), one_s_window=peak)
    return total


def read_chunk(ROOT, path, url, setting, selection, w_edges=None):
    with uproot.open(path) as root:
        events = root["events"]
        n = events.num_entries
        if n != 1000:
            raise ValueError(f"Expected a complete 1,000-event RECO chunk; found {n} entries in {url}")
        verify_chunk_identity(root["runs"], url, n)
        ids = metadata_ids(root)
        weights = foam_weights(events)

    beam = 130 if setting == "9x130" else 275
    df = ROOT.RDataFrame("events", str(path))
    tracks = "ReconstructedChargedParticles"
    args = [str(ids["CentralCKFTracks"]) + "u", "CentralCKFTracks.momentum.x.size()",
            str(ids["B0TrackerCKFTracks"]) + "u", "B0TrackerCKFTracks.momentum.x.size()",
            tracks + ".tracks_begin", tracks + ".tracks_end",
            "_" + tracks + "_tracks.collectionID", "_" + tracks + "_tracks.index"]
    args.extend(calo(c, ids) for c in CALOS)
    df = df.Define("bh_energy", "YeeBH::Energies(" + ", ".join(args) + ")")
    df = df.Define("bh_pair", f"YeeBH::Reconstruct({beam}, {momentum(tracks)}, {tracks}.charge,"
                   f" bh_energy, {momentum('TaggerTrackerReconstructedParticles')})")
    for detector in ("RomanPot", "OffM"):
        name = "Forward" + detector + "RecParticles"
        df = df.Define("bh_" + detector, f"YeeBH::protonMomentum({beam}, {momentum(name)}, {name}.energy)")
    df = df.Define("bh_p", "bh_RomanPot == -999. ? bh_OffM : bh_RomanPot")
    df = df.Define("bh_tag", "int(std::isfinite(bh_p) && bh_p > 0)")
    for col in ("mass", "w", "epz"):
        df = df.Define("bh_" + col, "bh_pair." + col)
    df = df.Define("bh_entry", "rdfentry_")
    result = df.AsNumpy(["bh_entry", "bh_mass", "bh_w", "bh_epz", "bh_tag"])
    # Event order can differ if ROOT's implicit multithreading was enabled by the caller.
    order = np.argsort(result["bh_entry"])
    if not np.array_equal(result["bh_entry"][order], np.arange(n)):
        raise ValueError(f"Missing or duplicate RECO entries: {url}")
    bins = selection_bins(result["bh_mass"][order], result["bh_w"][order],
                          result["bh_epz"][order], result["bh_tag"][order].astype(bool),
                          setting, selection)
    selected = bins >= 0
    counts = np.bincount(bins[selected], minlength=len(EDGES) - 1)
    sumw = np.bincount(bins[selected], weights=weights[selected], minlength=len(EDGES) - 1)
    sumw2 = np.bincount(bins[selected], weights=weights[selected]**2, minlength=len(EDGES) - 1)
    record = {"file": url, "n_generated": n, "generated_sumw": float(weights.sum()),
              "generated_sumw2": float(np.dot(weights, weights))}
    if w_edges is not None:
        record["file"] = url.rsplit("/", 1)[-1]
        record["w_mass"] = w_mass_moments(result["bh_mass"][order][selected],
                                          result["bh_w"][order][selected], weights[selected], w_edges)
    return record, counts, sumw, sumw2


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--setting", choices=SETTINGS, required=True)
    p.add_argument("--helicity", choices=HELICITIES, required=True)
    p.add_argument("--selection", choices=("inclusive", "proton-tagged"), required=True)
    p.add_argument("--max-files", type=int)
    p.add_argument("--start-file", type=int, default=0,
                   help="zero-based first file for independent validation subsets")
    p.add_argument("--w-edges", type=float, nargs="+",
                   help="also record weighted mass and exact 1S window counts in reconstructed W bins")
    p.add_argument("--cache-dir", type=Path, help="read locally staged RECO files by original basename")
    p.add_argument("--output", required=True, type=Path)
    opts = p.parse_args(argv)
    if opts.output.exists():
        p.error(f"output already exists: {opts.output}")
    end = FILES_PER_SAMPLE if opts.max_files is None else opts.start_file + opts.max_files
    if not 0 <= opts.start_file < end <= FILES_PER_SAMPLE:
        p.error("requested chunk range outside the sample")
    if opts.w_edges is not None:
        edges = np.asarray(opts.w_edges)
        if (len(edges) < 2 or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges) > 0.)
                or edges[0] != 20. or edges[-1] != W_MAX[opts.setting]):
            p.error(f"--w-edges must increase strictly from 20 to {W_MAX[opts.setting]:g} GeV")
    urls = file_urls(opts.setting, opts.helicity)[opts.start_file:end]
    import ROOT
    header = Path(__file__).with_name("bh_reconstruction.hxx").resolve()
    if not ROOT.gInterpreter.Declare(f'#include "{header.as_posix()}"'):
        raise RuntimeError("ROOT could not compile the RNTuple reconstruction adapter")
    chunks, counts = [], np.zeros(len(EDGES) - 1, dtype=np.int64)
    sumw, sumw2 = np.zeros(len(EDGES) - 1), np.zeros(len(EDGES) - 1)
    with tempfile.TemporaryDirectory() as work:
        for index, url in enumerate(urls, 1):
            name = url.rsplit("/", 1)[1]
            print(f"[{index}/{len(urls)}] {name}", file=sys.stderr, flush=True)
            if opts.cache_dir:
                path = opts.cache_dir / name
            else:
                path = Path(work) / "chunk.root"
                https = url.replace("root://", "https://", 1).replace(":8443//", ":8443/", 1)
                with urlopen(https, timeout=180) as src, path.open("wb") as dst:
                    copyfileobj(src, dst)
            record, hist, weighted, squared = read_chunk(ROOT, path, url, opts.setting, opts.selection, opts.w_edges)
            chunks.append(record)
            counts += hist
            sumw += weighted
            sumw2 += squared
    output = dict(sample=sample_name(opts.setting, opts.helicity), setting=opts.setting,
                  helicity=opts.helicity, selection=opts.selection,
                  generated_sumw=sum(c["generated_sumw"] for c in chunks),
                  generated_sumw2=sum(c["generated_sumw2"] for c in chunks),
                  sumw_bins=sumw.tolist(), sumw2_bins=sumw2.tolist(),
                  n_generated=sum(c["n_generated"] for c in chunks), counts=counts.tolist(),
                  mass_edges_GeV=EDGES.tolist(), w_range_GeV=[20., W_MAX[opts.setting]],
                  sigma_epz_range_GeV=[16.2, 19.8], chunks=chunks)
    if opts.w_edges is not None:
        output["w_mass"] = total_w_moments(chunks, opts.w_edges)
    opts.output.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(output, allow_nan=False) + "\n"
    with opts.output.open("x") as out:
        try:
            out.write(payload)
            out.flush()
        except OSError:
            opts.output.unlink(missing_ok=True)
            raise


if __name__ == "__main__":
    main()
