import json
import subprocess
import sys
from pathlib import Path
from urllib.parse import urlsplit

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "extensions" / "ditau" / "samples.py"


def run(*args, check=True):
    return subprocess.run([sys.executable, str(SCRIPT), *args], check=check,
                          capture_output=True, text=True)


@pytest.mark.parametrize("name,energy,total", [
    ("exclusive-Upsilon1S-Ditau", 130, 252064718655),
    ("exclusive-Upsilon1S-hiacc-Ditau", 275, 234240608247),
    ("exclusive-Upsilon1S-hidiv-Ditau", 275, 234267439368),
])
def test_sample_inventory(name, energy, total):
    full = json.loads(run("--sample", name).stdout)
    files = full["files"]
    assert full["sample"] == name
    assert full["beam_e_GeV"] == 9 and full["beam_p_GeV"] == energy
    assert len(files) == len({r["url"] for r in files}) == full["files_in_sample"] == 1000
    assert len({r["run"] for r in files}) == 10
    assert sum(r["size"] for r in files) == full["bytes_in_sample"] == total
    assert all(f"/{name}/FILE/" in row["url"] for row in files)
    assert files == sorted(files, key=lambda row: row["url"])
    assert files[-1:] == json.loads(run("--sample", name, "--offset", "999", "--limit", "2").stdout)["files"]


def test_breaks_into_shards_and_preserves_urls(tmp_path):
    name = "exclusive-Upsilon1S-Ditau"
    base = ["--sample", name]
    a = json.loads(run(*base, "--limit", "2").stdout)["files"]
    b = json.loads(run(*base, "--offset", "2", "--limit", "2").stdout)["files"]
    assert a + b == json.loads(run(*base, "--limit", "4").stdout)["files"]
    assert a[0]["size"] == 249250835
    out = tmp_path / "nested" / "selection.json"
    run(*base, "--limit", "1", "--protocol", "https", "--output", str(out))
    https = json.loads(out.read_text())["files"][0]
    assert urlsplit(https["url"]).scheme == "https" and urlsplit(a[0]["url"]).scheme == "root"
    assert urlsplit(https["url"]).path == urlsplit(a[0]["url"]).path[1:]
    assert https["run"] == a[0]["run"]
    assert urlsplit(https["url"]).path.endswith("130x10_0.0000.eicrecon.edm4eic.root")


@pytest.mark.parametrize("options", [["--offset", "-1"], ["--offset", "1000"], ["--limit", "0"], ["--stride", "0"]])
def test_invalid_range(options):
    assert run("--sample", "exclusive-Upsilon1S-Ditau", *options, check=False).returncode != 0

def test_stride_spans_all_ten_runs_and_limit_counts_selected_files():
    base = ["--sample", "exclusive-Upsilon1S-Ditau"]
    items = json.loads(run(*base, "--stride", "100").stdout)["files"]
    assert len(items) == len({r["run"] for r in items}) == 10
    assert all(".0000.eicrecon.edm4eic.root" in r["url"] for r in items)
    assert items[2:5] == json.loads(run(*base, "--stride", "100", "--offset", "200",
                                        "--limit", "3").stdout)["files"]
