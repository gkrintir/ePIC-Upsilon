"""The shareable URL lists must follow the pinned public catalogue verbatim."""
from pathlib import Path

import pytest

from extensions.ditau.samples import SAMPLES, select


@pytest.mark.parametrize("protocol, label", [("https", "https"), ("root", "xrootd")])
def test_plain_reco_file_list(protocol, label):
    groups = [select(s, protocol=protocol)["files"] for s in SAMPLES]
    expected = [r["url"] for group in groups for r in group]
    path = Path(__file__).resolve().parents[1] / "extensions" / "ditau" / f"reco-files-{label}.txt"
    assert path.read_bytes() == ("\n".join(expected) + "\n").encode("ascii")
    assert sorted(map(len, groups)) == [1000, 1000, 1000]
    assert len(set(expected)) == 3000
