#!/usr/bin/env python3
"""Audit an original EpIC BH-only high-mass HepMC3 ASCII run and its TFoam weights."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finite(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite value: {text}")
    return value


class Event:
    def __init__(self, number):
        self.number = number
        self.weight = None
        self.mass = None
        self.beams = {}
        self.final_leptons = []
        self.gev = False

    def particle(self, fields):
        # P id mother pdg px py pz E m status
        pdg, status = int(fields[3]), int(fields[9])
        if status == 4:
            if pdg in self.beams:
                raise ValueError(f"Duplicate beam particle in event {self.number}")
            self.beams[pdg] = finite(fields[7])
        elif status == 1 and abs(pdg) in (11, 13, 15):
            self.final_leptons.append(pdg)
        elif (pdg, status) == (22, 3):
            if self.mass is not None:
                raise ValueError(f"Multiple timelike photons in event {self.number}")
            px, py, pz, energy = map(finite, fields[4:8])
            self.mass = math.sqrt(energy**2 - px**2 - py**2 - pz**2)

    def check(self, proton_energy):
        if not self.gev or sorted(self.beams) != [11, 2212]:
            raise ValueError(f"Missing GeV e-p beam record in event {self.number}")
        if not all(math.isclose(self.beams[pdg], expected, abs_tol=1e-4, rel_tol=0.)
                   for pdg, expected in [(11, 9), (2212, proton_energy)]):
            raise ValueError(f"Wrong beam energies in event {self.number}: {self.beams}")
        if sorted(self.final_leptons) != [-11, 11, 11]:
            raise ValueError(f"Expected scattered electron and dielectron pair in event {self.number}")
        if self.mass is None or not (8.0 - 1e-7 <= self.mass <= 14.0 + 1e-7):
            raise ValueError(f"Event {self.number}: timelike photon outside the 8–14 GeV sample")
        if self.weight is None or self.weight < 0:
            raise ValueError(f"Event {self.number}: missing or negative EpIC GenCrossSection weight")


def audit(source, energy, helicity):
    proton_energy = int(energy.split("x")[1])
    attributes = {}
    version = None
    count = 0
    sumw = sumw2 = 0.
    chunk_sumw, chunk_sumw2 = [], []
    mass_min = weight_min = math.inf
    mass_max = weight_max = -math.inf
    started = ended = False
    event = None

    def finish_event():
        nonlocal count, sumw, sumw2, weight_min, weight_max, mass_min, mass_max
        if event is None:
            return
        event.check(proton_energy)
        if event.number != count:
            raise ValueError(f"Expected original EpIC event {count}, found {event.number}")
        if count % 1000 == 0:
            chunk_sumw.append(0.)
            chunk_sumw2.append(0.)
        chunk_sumw[-1] += event.weight
        chunk_sumw2[-1] += event.weight**2
        count += 1
        sumw += event.weight
        sumw2 += event.weight**2
        weight_min, weight_max = min(weight_min, event.weight), max(weight_max, event.weight)
        mass_min, mass_max = min(mass_min, event.mass), max(mass_max, event.mass)

    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line or line.startswith("HepMC::Version"):
                continue
            if line == "HepMC::Asciiv3-START_EVENT_LISTING":
                if started:
                    raise ValueError("Multiple HepMC3 runs in one source")
                started = True
                continue
            if not started or ended:
                raise ValueError("Expected a single HepMC3 ASCII run")
            if line == "HepMC::Asciiv3-END_EVENT_LISTING":
                finish_event()
                ended = True
            elif line.startswith("E "):
                finish_event()
                event = Event(int(line.split()[1]))
            elif line.startswith("P ") and event is not None:
                event.particle(line.split())
            elif line.startswith("U ") and event is not None:
                event.gev = line.split()[1] == "GEV"
            elif line.startswith("A 0 GenCrossSection ") and event is not None:
                if event.weight is not None:
                    raise ValueError(f"Duplicate event weight in event {event.number}")
                event.weight = finite(line.split()[3])
            elif line.startswith("A "):
                # Run attributes have no integer owner field. Keep them even
                # when EpIC writes them after the last generated event.
                _, name, value = line.split(maxsplit=2)
                if name in ("service_name", "generated_events_number", "integrated_cross_section_value",
                            "integrated_cross_section_uncertainty", "suprocesses_type",
                            "lepton_polarisation", "hadron_polarisation"):
                    if name in attributes:
                        raise ValueError(f"Duplicate EpIC run attribute: {name}")
                    attributes[name] = value
            elif line.startswith("T EPIC\\|"):
                version = line.split("\\|")[1]

    expected_attributes = {"service_name": "DDVCSGeneratorService", "suprocesses_type": "BH",
                           "lepton_polarisation": "1" if helicity == "hplus" else "-1",
                           "hadron_polarisation": "0|0|0"}
    for key, value in expected_attributes.items():
        if attributes.get(key) != value:
            raise ValueError(f"Expected run attribute {key}={value}, found {attributes.get(key)}")
    if not version or not ended or count == 0 or count != int(attributes.get("generated_events_number", -1)):
        raise ValueError("Incomplete original EpIC run or generated-event count mismatch")
    # EpIC's GenerationInformation reports these two *run* quantities in nb.
    # The event-owned GenCrossSection instead contains the relative TFoam weight.
    sigma_pb = finite(attributes["integrated_cross_section_value"]) * 1000.
    sigma_error_pb = finite(attributes["integrated_cross_section_uncertainty"]) * 1000.
    if sigma_pb <= 0 or sigma_error_pb < 0 or sumw <= 0:
        raise ValueError("Invalid EpIC integrated cross section, integration error or weight sum")
    return {"energy": energy, "helicity": helicity, "n_generated": count,
            "sigma_pb": sigma_pb, "sigma_error_pb": sigma_error_pb,
            "sumw": sumw, "sumw2": sumw2, "weight_range": [weight_min, weight_max],
            "chunk_size": 1000, "chunk_sumw": chunk_sumw, "chunk_sumw2": chunk_sumw2,
            "observed_pair_mass_range_GeV": [mass_min, mass_max], "source_sha256": file_sha256(source),
            "generator": "EpIC", "generator_version": version, "subprocess": "BH"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Complete pre-afterburner .hepmc or .hepmc.gz file")
    parser.add_argument("--energy", choices=["9x130", "9x275"], required=True)
    parser.add_argument("--helicity", choices=["hminus", "hplus"], required=True)
    args = parser.parse_args()
    try:
        result = audit(args.source, args.energy, args.helicity)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ValueError, IndexError, KeyError, EOFError, OSError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
