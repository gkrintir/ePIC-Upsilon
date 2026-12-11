#!/usr/bin/env python3
"""List public DDVCS Bethe–Heitler RECO URLs for one beam configuration and helicity."""

import argparse
import hashlib


BASE_URL = "root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST/ddvcs-ee-bh-1M"
SETTINGS = ("9x130", "9x275-hiacc", "9x275-hidiv")
HELICITIES = ("hminus", "hplus")
FILES_PER_SAMPLE = 1000

# SHA-256 of the relative paths (one per line, trailing LF), extracted from
# the pinned inventory linked in inputs/README.md. These identify file lists.
PATH_DIGESTS = {
    "ab_9x130_ddvcs_ee_bhonly_hminus": "87d5db9858d75cb44d3aa35c4c85bcc4914532d7ed6fe782d79f453a78452d79",
    "ab_9x130_ddvcs_ee_bhonly_hplus": "1411e083583f90a3e2e4c5115bb021aeb25aeda3d12fd49941b2aed81d2d2280",
    "ab_9x275_ddvcs_ee_bhonly_hminus_hiacc": "2557ef53d92364fda6dcce88ad9a116d301a1c538581c7ea2c5389bdca8eab05",
    "ab_9x275_ddvcs_ee_bhonly_hplus_hiacc": "59ef609725a05a3e9545db972af8c05a8d2a6edd20069bac019615327cfe9149",
    "ab_9x275_ddvcs_ee_bhonly_hminus_hidiv": "3bf89c1d17f02a131e5b10a160efdd90be4a7b44efd0c7f3127697a7ef802578",
    "ab_9x275_ddvcs_ee_bhonly_hplus_hidiv": "20fb1aabd43b7ea354c382f04d929e7e4a95c0667add18494ac0242103bd8f82",
}


def sample_name(setting, helicity):
    if setting not in SETTINGS or helicity not in HELICITIES:
        raise ValueError(f"unknown DDVCS beam setting or helicity: {setting}, {helicity}")
    energy, _, optics = setting.partition("-")
    return f"ab_{energy}_ddvcs_ee_bhonly_{helicity}" + (f"_{optics}" if optics else "")


def file_urls(setting, helicity, max_files=None):
    """Return the first max_files URLs from the verified sample, or all of them."""
    sample = sample_name(setting, helicity)
    if max_files is not None and not 1 <= max_files <= FILES_PER_SAMPLE:
        raise ValueError(f"max-files must be between 1 and {FILES_PER_SAMPLE}")
    paths = [
        f"FILE/{sample}/plain/RECO_RNTUPLE/{sample}.{chunk:04d}.eicrecon.edm4eic.root"
        for chunk in range(FILES_PER_SAMPLE)
    ]
    digest = hashlib.sha256(("\n".join(paths) + "\n").encode("ascii")).hexdigest()
    if digest != PATH_DIGESTS[sample]:
        raise ValueError(f"paths differ from the pinned DDVCS inventory for {sample}")
    return [f"{BASE_URL}/{path}" for path in paths[:max_files]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--setting", required=True, choices=SETTINGS)
    parser.add_argument("--helicity", required=True, choices=HELICITIES)
    parser.add_argument("--max-files", type=int, help="restrict the list to the first N files")
    args = parser.parse_args()
    try:
        urls = file_urls(args.setting, args.helicity, args.max_files)
    except ValueError as error:
        parser.error(str(error))
    print("\n".join(urls))


if __name__ == "__main__":
    main()
