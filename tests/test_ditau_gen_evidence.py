"""Reconcile aggregate physics results. The separate file inventory is public EDM only."""
import gzip
import json
from pathlib import Path

from extensions.ditau.gen_overview import compare
from extensions.ditau.gen_validate import code_receipt, read_audit
from extensions.ditau.samples import SAMPLES, select

DATA = Path(__file__).parents[1] / "extensions" / "ditau" / "gen_validation"


def test_compact_inventories_and_independent_event_counts():
    path = DATA / "audit.json.gz"
    compact = json.loads(gzip.decompress(path.read_bytes()))
    assert compact["analysis_sha256"] == code_receipt()
    for setting in compact["samples"].values():
        assert not {"first_flagged", "worst_events", "files"}.intersection(setting)
    audit = read_audit(path)
    matched = json.loads((DATA / "source_to_edm.json").read_text())["samples"]
    sectors = {s["sample"]:s for p in DATA.glob("archive_9x*.json") if (s:=json.loads(p.read_text()))}
    assert set(sectors) == set(audit["samples"]) == set(matched) == set(SAMPLES)
    for name in SAMPLES:
        a = audit["samples"][name]
        files = select(name, stride=50, protocol="https")["files"]
        assert [r["url"] for r in a["files"]] == [r["url"] for r in files]
        assert all(len(r["sha256"]) == 64 for r in a["files"])
        paired = matched[name]["source_to_edm"]["counts"]
        assert paired["source_files"] == sectors[name]["sources_scanned"] == 10
        assert paired["edm_blocks"] == a["n_files"] == 20
        assert paired["events"] == a["n_events"] == 20_000
        assert paired["tau_legs"] == a["metrics"]["flight_mm"]["n"] == 40_000
        assert sectors[name]["counts"]["events"] == 1_000_000
    assert sum(m["source_to_edm"]["counts"]["generator_particles"] for m in matched.values()) == 944574


def test_full_source_pdg_comparison_replays():
    stored = json.loads((DATA / "branching.json").read_text())
    assert stored == compare(sorted(DATA.glob("archive_9x*.json")))
