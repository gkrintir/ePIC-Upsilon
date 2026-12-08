#!/usr/bin/env python3
"""List the three SLIGHT Υ(1S)→ττ productions or select a deterministic file range.

This is an offline catalogue. It never contacts the door. A successful selection
does not guarantee availability. Beam energies refer to the generated beams;
the optics strings in run names (e.g. 130x10) refer to the beamline settings.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

COMMIT = "185c71e9a5d527a12367f5a2c5995d9347a8f871"
SOURCE = f"https://github.com/rahmans1/upsilon-analysis-example/blob/{COMMIT}/lists/upsilon-1M.files.txt.gz"
SOURCE_DATE = "2026-12-08T16:55:25+00:00"
SOURCE_SHA256 = "ab2335a9b9f03f7a844ed96921e33ad4af6e7e457af186ba276558ab679a9662"
SUBSET_SHA256 = "9a80d47c0140834307b0260f0451fa1bb11bff13fdf3a103031804319aa21159"
CATALOGUE = Path(__file__).with_name("catalogue.txt.gz")
AREA = "jlab-osdf-ro/eic/EPIC/work/USER_TEST/upsilon-1M"
DOORS = {
    "root": f"root://dtn2304.jlab.org:8443//{AREA}",
    "https": f"https://dtn2304.jlab.org:8443/{AREA}",
}
SAMPLES = {
    "exclusive-Upsilon1S-Ditau": (9, 130, "IP6 ep"),
    "exclusive-Upsilon1S-hiacc-Ditau": (9, 275, "IP6 high acceptance"),
    "exclusive-Upsilon1S-hidiv-Ditau": (9, 275, "IP6 high divergence"),
}


def inventory():
    """Read only rows present verbatim in the pinned upstream listing."""
    rows = gzip.decompress(CATALOGUE.read_bytes())
    if hashlib.sha256(rows).hexdigest() != SUBSET_SHA256:
        raise ValueError("the catalogue no longer matches the pinned source")
    groups = {s: [] for s in SAMPLES}
    for line in rows.decode("ascii").splitlines():
        size, rel = line.split()
        sample, _, run, *_ = rel.split("/")
        groups[sample].append((rel, int(size), run))
    return groups


def select(sample, *, offset=0, limit=None, stride=1, protocol="root"):
    """Return one named sample, never mixing 9×275 optics configurations."""
    rows = inventory()[sample]
    if not 0 <= offset < len(rows):
        raise ValueError(f"offset must be between 0 and {len(rows) - 1}")
    if limit is not None and limit <= 0:
        raise ValueError("limit must be positive (omit it for all remaining files)")
    if stride <= 0:
        raise ValueError("stride must be positive")
    base = DOORS[protocol]
    e, p, optics = SAMPLES[sample]
    end = None if limit is None else offset + limit * stride
    return {
        "sample": sample,
        "base": base,
        "source": SOURCE,
        "catalogue_commit": COMMIT,
        "catalogue_made": SOURCE_DATE,
        "catalogue_sha256": SOURCE_SHA256,
        "subset_sha256_uncompressed": SUBSET_SHA256,
        "generator": "SLIGHT",
        "beam_e_GeV": e,
        "beam_p_GeV": p,
        "optics": optics,
        "files_in_sample": len(rows),
        "bytes_in_sample": sum(row[1] for row in rows),
        "offset": offset,
        "stride": stride,
        "files": [
            {"url": f"{base}/{rel}", "size": size, "run": run}
            for rel, size, run in rows[offset:end:stride]
        ],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=SAMPLES, help="exact production name; omit to list available samples")
    parser.add_argument("--output", type=Path, help="selection JSON; defaults to stdout")
    parser.add_argument("--offset", type=int, default=0, help="zero-based first file in the upstream list")
    parser.add_argument("--stride", type=int, default=1, help="spacing between selected catalogue rows (100 selects one chunk per run)")
    parser.add_argument("--limit", type=int, help="maximum files starting at offset (default all remaining)")
    parser.add_argument("--protocol", choices=DOORS, default="root", help="read-only door protocol")
    args = parser.parse_args(argv)
    if args.sample is None:
        if args.output or args.offset or args.stride != 1 or args.limit is not None:
            parser.error("select a --sample first")
        for name, rows in inventory().items():
            e, p, optics = SAMPLES[name]
            print(f"{name}\t{e}x{p} GeV\t{optics}\t{len(rows)} files\t{sum(r[1] for r in rows)} bytes")
        return
    try:
        selection = select(args.sample, offset=args.offset, limit=args.limit, stride=args.stride, protocol=args.protocol)
    except ValueError as exc:
        parser.error(str(exc))
    result = json.dumps(selection, indent=2) + "\n"
    if args.output is None:
        print(result, end="")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(result, encoding="utf-8")


if __name__ == "__main__":
    main()
