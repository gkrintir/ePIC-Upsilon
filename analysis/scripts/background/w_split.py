"""Verify that the two BH templates use disjoint original events within each helicity."""
import json
from pathlib import Path

from .project_bh import inspect_template


def _read_stream(paths):
    by_helicity = {}
    common_config = None
    for path in paths:
        template = json.loads(Path(path).read_text())
        helicity = template["helicity"]
        # Resolves each public filename to its original production chunk,
        # including checks on the setting, selection and generated denominator.
        chunks = inspect_template(template)
        grid = template["w_mass"]
        window = grid["one_s_window"]
        config = (template["setting"], template["selection"],
                  grid["w_edges_GeV"], grid["mass_edges_GeV"],
                  window["mass_center_GeV"], window["mass_halfwidth_GeV"])
        if common_config is not None and config != common_config:
            raise ValueError("Helicity files disagree on setting, selection or W/mass binning")
        if helicity in by_helicity:
            raise ValueError(f"Duplicate {helicity} template in the same stream")
        common_config = config
        by_helicity[helicity] = template["sample"], chunks
    if set(by_helicity) != {"hminus", "hplus"}:
        raise ValueError("Each stream requires one template per beam helicity")
    return common_config, by_helicity


def check_disjoint_streams(calibration_paths, validation_paths):
    """Reject reused original chunks and summarize generated exposures by helicity."""
    cal_config, calibration = _read_stream(calibration_paths)
    val_config, validation = _read_stream(validation_paths)
    if cal_config != val_config:
        raise ValueError("Calibration and validation settings, selections or W/mass bins differ")
    summary = {}
    for helicity in sorted(calibration):
        sample, cal_chunks = calibration[helicity]
        _, val_chunks = validation[helicity]
        overlaps = sorted(cal_chunks.keys() & val_chunks.keys())
        if overlaps:
            raise ValueError(f"Calibration and validation overlap for {sample} in chunks {overlaps}")
        record = {"sample": sample, "setting": cal_config[0], "selection": cal_config[1]}
        for stream, chunks in (("calibration", cal_chunks), ("validation", val_chunks)):
            record[stream] = {"n_chunks": len(chunks), "min_chunk_id": min(chunks),
                              "max_chunk_id": max(chunks),
                              "n_generated": sum(c["n_generated"] for c in chunks.values())}
        summary[helicity] = record
    return summary
