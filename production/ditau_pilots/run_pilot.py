#!/usr/bin/env python3
"""End-to-end ePIC 26.12.1 pilot generator, afterburner, npsim, and eicrecon runner.

Executes inside eicweb/eic_xl:26.12.1-stable (or directly when already inside the
ePIC 26.12.1 container environment).
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import threading
import time
from typing import Any, Dict, List, Optional, Tuple

EICRECON_SEM = threading.Semaphore(2)
BUILD_LOCK = threading.Lock()

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from production.ditau_pilots.catalog import (
    BEAM_CONFIGS,
    CARDS_ROOT,
    DEFAULT_FULL_SIMRECO_PILOT_IDS,
    get_pilot_samples,
    materialize_cards,
    render_cepgen_ditau_card,
    render_estarlight_card,
)

DEFAULT_IMAGE = "eicweb/eic_xl:26.12.1-stable"
DEFAULT_WORK_ROOT = REPO_ROOT / "work" / "ditau_pilots"
DEFAULT_CEPGEN_INSTALL = Path("/home/antigravity/work/cepgen-install")

SLIGHT_UNIT_TO_PB = {
    "femtobarn": 1.0e-3,
    "femtob": 1.0e-3,
    "fb": 1.0e-3,
    "picobarn": 1.0,
    "picob": 1.0,
    "pb": 1.0,
    "nanobarn": 1.0e3,
    "nanob": 1.0e3,
    "nb": 1.0e3,
    "microbarn": 1.0e6,
    "microb": 1.0e6,
    "ub": 1.0e6,
    "millibarn": 1.0e9,
    "millib": 1.0e9,
    "mb": 1.0e9,
    "barn": 1.0e12,
}


def parse_estarlight_cross_section_pb(log_text: str, inclusive_total: bool = False) -> float:
    """Extract eSTARlight cross section from stdout and convert to pb.

    e_starlight prints both:
      - 'Total cross section: <val> <unit>.' (unbranched total coherent VM cross section)
      - 'The cross section of the generated sample is <val> <unit>.' (sigma * BR of chosen decay)
    """
    units_re = "|".join(sorted(SLIGHT_UNIT_TO_PB.keys(), key=len, reverse=True))
    if inclusive_total:
        pat = re.compile(rf"Total\s+cross\s+section\s*:\s*([0-9.+\-eE]+)\s*({units_re})\.?", re.IGNORECASE)
    else:
        pat = re.compile(
            rf"cross\s+section\s+of\s+the\s+generated\s+sample\s+is\s+([0-9.+\-eE]+)\s*({units_re})\.?",
            re.IGNORECASE,
        )
    matches = pat.findall(log_text)
    if not matches and not inclusive_total:
        pat_fallback = re.compile(rf"Total\s+cross\s+section\s*:\s*([0-9.+\-eE]+)\s*({units_re})\.?", re.IGNORECASE)
        matches = pat_fallback.findall(log_text)
    if not matches:
        raise ValueError("Could not parse cross section from e_starlight log")
    val_str, unit = matches[-1]
    return float(val_str) * SLIGHT_UNIT_TO_PB[unit.lower()]


def parse_cepgen_cross_section_pb(log_text: str, hepmc_path: Optional[Path] = None) -> Tuple[float, float]:
    """Extract CepGen integrated cross section (pb) from HepMC3 C-line or stdout."""
    if hepmc_path is not None and hepmc_path.is_file():
        with hepmc_path.open("r", encoding="utf-8", errors="replace") as handle:
            for idx, line in enumerate(handle):
                if line.startswith("C "):
                    parts = line.strip().split()
                    if len(parts) >= 3:
                        val = float(parts[1])
                        err = float(parts[2])
                        if val > 0.0:
                            return val, err
                if idx > 2000:
                    break
    ansi_clean = re.sub(r"\x1b\[[0-9;]*m", "", log_text)
    m = re.search(
        r"cross[- ]section[^0-9+\-]*([0-9.+\-eE]+)\s*(?:\+/-\s*|±\s*)([0-9.+\-eE]+)\s*(fb|pb|nb|ub|mb)?",
        ansi_clean,
        re.IGNORECASE,
    )
    if m:
        scale = SLIGHT_UNIT_TO_PB.get((m.group(3) or "pb").lower(), 1.0)
        return float(m.group(1)) * scale, float(m.group(2)) * scale
    raise ValueError("Could not extract CepGen integrated cross section from HepMC3 or log")


def in_epic_container() -> bool:
    return Path("/opt/detector/epic-26.12.1/bin/thisepic.sh").is_file() and shutil.which("npsim") is not None


def run_cmd(
    cmd: List[str],
    cwd: Path,
    log_path: Optional[Path] = None,
    env: Optional[Dict[str, str]] = None,
) -> str:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    output = proc.stdout or ""
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(output, encoding="utf-8")
    if proc.returncode != 0:
        tail = "\n".join(output.splitlines()[-60:])
        raise RuntimeError(f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n{tail}")
    return output


def build_helpers_in_container(bin_dir: Path) -> None:
    with BUILD_LOCK:
        bin_dir.mkdir(parents=True, exist_ok=True)
        src_dir = REPO_ROOT / "production" / "ditau_pilots" / "src"
        norm_bin = bin_dir / "normalize_hepmc3"
        py8_bin = bin_dir / "run_pythia8_hepmc3"

        hepmc_prefix = subprocess.check_output(["HepMC3-config", "--prefix"], text=True).strip()
        py8_cflags = subprocess.check_output(["pythia8-config", "--cflags"], text=True).strip().split()
        py8_libs = subprocess.check_output(["pythia8-config", "--libs"], text=True).strip().split()
        py8_libdir = subprocess.check_output(["pythia8-config", "--libdir"], text=True).strip()

        common_flags = [
            *py8_cflags,
            "-O2",
            "-std=c++20",
            f"-I{hepmc_prefix}/include",
            f"-L{hepmc_prefix}/lib",
            f"-L{py8_libdir}",
            "-lHepMC3",
            *py8_libs,
            "-ldl",
            f"-Wl,-rpath,{hepmc_prefix}/lib",
            f"-Wl,-rpath,{py8_libdir}",
        ]
        for src_name, out_bin in [
            ("normalize_hepmc3.cc", norm_bin),
            ("run_pythia8_hepmc3.cc", py8_bin),
        ]:
            src_file = src_dir / src_name
            if not out_bin.exists() or out_bin.stat().st_mtime < src_file.stat().st_mtime:
                run_cmd(["g++", str(src_file), "-o", str(out_bin), *common_flags], cwd=bin_dir)


def execute_sample_inside_container(
    sample: Dict[str, Any],
    work_root: Path,
    evgen_events: int,
    simreco_events: int,
    do_simreco: bool,
    cepgen_install: Path,
    jana_threads: int = 4,
    reuse_evgen: bool = False,
) -> Dict[str, Any]:
    sample_id = sample["id"]
    setting = sample["setting"]
    beam_cfg = BEAM_CONFIGS[setting]
    sample_dir = work_root / "samples" / sample_id
    evgen_dir = sample_dir / "evgen"
    full_dir = sample_dir / "full"
    reco_dir = sample_dir / "reco"
    log_dir = sample_dir / "logs"
    for d in (evgen_dir, full_dir, reco_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    bin_dir = work_root / "bin"
    build_helpers_in_container(bin_dir)
    norm_bin = bin_dir / "normalize_hepmc3"
    py8_bin = bin_dir / "run_pythia8_hepmc3"

    gen = sample["generator"]
    ab_base = evgen_dir / f"{sample_id}_ab"
    ab_tree = evgen_dir / f"{sample_id}_ab.hepmc3.tree.root"
    meta_path = sample_dir / "pilot_meta.json"

    reused = False
    if reuse_evgen and meta_path.is_file() and ab_tree.is_file():
        prev = json.loads(meta_path.read_text(encoding="utf-8"))
        if int(prev.get("evgen_events", -1)) == evgen_events and float(prev.get("cross_section_pb", 0.0)) > 0.0:
            xsec_pb = float(prev["cross_section_pb"])
            xsec_err_pb = float(prev.get("cross_section_err_pb", 0.0))
            t_evgen = float(prev.get("evgen_seconds", 0.0))
            reused = True

    if not reused:
        t0 = time.monotonic()
        norm_hepmc = evgen_dir / f"{sample_id}.orderA.hepmc"
        xsec_pb = 0.0
        xsec_err_pb = 0.0

        if norm_hepmc.exists():
            norm_hepmc.unlink()

        if gen == "estarlight":
            # Render pilot card with exact requested evgen_events into evgen_dir/slight.in
            slight_base = f"slight_{sample_id}"
            raw_hepmc = evgen_dir / f"{slight_base}.hepmc"
            if raw_hepmc.exists():
                raw_hepmc.unlink()
            slight_in = evgen_dir / "slight.in"
            slight_in.write_text(
                render_estarlight_card(
                    base_name=slight_base,
                    beam_energy=sample["beam_energy"],
                    prod_mode=sample["prod_mode"],
                    prod_pid=sample["prod_pid"],
                    q2_min=sample["q2_min_GeV2"],
                    q2_max=sample["q2_max_GeV2"],
                    n_events=evgen_events,
                    seed=sample["seed"],
                    comment=f"Pilot run for {sample_id}",
                ),
                encoding="utf-8",
            )
            slight_log = run_cmd(["e_starlight", "slight.in"], cwd=evgen_dir, log_path=log_dir / "estarlight.log")
            xsec_pb = parse_estarlight_cross_section_pb(
                slight_log, inclusive_total=bool(sample.get("pythia8_decay"))
            )
            norm_cmd = [
                str(norm_bin),
                "--mode",
                "estarlight",
                "--input",
                str(raw_hepmc),
                "--output",
                str(norm_hepmc),
                "--mother-pdg",
                str(sample["mother_pdg"]),
                "--seed",
                str(sample["seed"]),
                "--expect-events",
                str(evgen_events),
                "--xsec-pb",
                f"{xsec_pb:.10g}",
            ]
            if sample.get("pythia8_decay"):
                norm_cmd.append("--pythia8-decay")
            run_cmd(norm_cmd, cwd=evgen_dir, log_path=log_dir / "normalize_hepmc3.log")

        elif gen == "cepgen":
            cepgen_build = cepgen_install.parent / "cepgen-build"
            cepgen_bin = (
                cepgen_build / "bin" / "cepgen"
                if (cepgen_build / "bin" / "cepgen").is_file()
                else cepgen_install / "bin" / "cepgen"
            )
            if not cepgen_bin.is_file():
                raise FileNotFoundError(f"CepGen binary not found at {cepgen_bin}")
            raw_hepmc = evgen_dir / f"{sample_id}.raw.hepmc"
            if raw_hepmc.exists():
                raw_hepmc.unlink()
            pilot_cfg = evgen_dir / "pilot_cfg.py"
            pilot_cfg.write_text(
                render_cepgen_ditau_card(
                    beam_energy=sample["beam_energy"],
                    q2_e_min=sample["q2_min_GeV2"],
                    q2_e_max=sample["q2_max_GeV2"],
                    m_min=sample["m_min_GeV"],
                    m_max=sample["m_max_GeV"],
                    n_events=evgen_events,
                    seed=sample["seed"],
                    output_hepmc=str(raw_hepmc),
                ),
                encoding="utf-8",
            )
            env = dict(os.environ)
            lib_dirs = [
                str(cepgen_build),
                str(cepgen_install / "lib"),
                str(cepgen_install / "lib64"),
            ]
            env["LD_LIBRARY_PATH"] = ":".join(lib_dirs + [env.get("LD_LIBRARY_PATH", "")])
            env["CEPGEN_PATH"] = str(cepgen_build if cepgen_build.is_dir() else cepgen_install)
            env["PYTHONPATH"] = ":".join(
                [
                    str(evgen_dir),
                    str(cepgen_install.parent / "cepgen-src" / "python"),
                    str(cepgen_build / "python_modules"),
                    str(cepgen_build),
                    env.get("PYTHONPATH", ""),
                ]
            )
            cg_log = run_cmd(
                [str(cepgen_bin), "-i", "pilot_cfg.py"],
                cwd=evgen_dir,
                log_path=log_dir / "cepgen.log",
                env=env,
            )
            xsec_pb, xsec_err_pb = parse_cepgen_cross_section_pb(cg_log, raw_hepmc)
            run_cmd(
                [
                    str(norm_bin),
                    "--mode",
                    "cepgen",
                    "--pythia8-decay-taus",
                    "--seed",
                    str(sample["seed"]),
                    "--expect-events",
                    str(evgen_events),
                    "--input",
                    str(raw_hepmc),
                    "--output",
                    str(norm_hepmc),
                    "--xsec-pb",
                    f"{xsec_pb:.10g}",
                    "--xsec-err-pb",
                    f"{xsec_err_pb:.10g}",
                ],
                cwd=evgen_dir,
                log_path=log_dir / "normalize_hepmc3.log",
            )

        elif gen == "pythia8":
            card_path = CARDS_ROOT / sample["card"]
            py8_json = evgen_dir / "pythia8_summary.json"
            py8_cmd = [
                str(py8_bin),
                "--cmnd",
                str(card_path),
                "--output",
                str(norm_hepmc),
                "--events",
                str(evgen_events),
                "--seed",
                str(sample["seed"]),
                "--q2-min",
                str(sample["q2_min_GeV2"]),
                "--q2-max",
                str(sample["q2_max_GeV2"]),
                "--summary-json",
                str(py8_json),
            ]
            run_cmd(py8_cmd, cwd=evgen_dir, log_path=log_dir / "pythia8.log")
            py8_meta = json.loads(py8_json.read_text(encoding="utf-8"))
            xsec_pb = float(py8_meta["sigma_accepted_pb"])
            xsec_err_pb = float(py8_meta["sigma_accepted_err_pb"])
        else:
            raise ValueError(f"Unsupported generator: {gen}")

        # Step 2: Run ePIC afterburner (abconv -> .hepmc3.tree.root)
        run_cmd(
            [
                "abconv",
                "-p",
                beam_cfg["abconv_preset"],
                "--plot-off",
                "-o",
                str(ab_base),
                str(norm_hepmc),
            ],
            cwd=evgen_dir,
            log_path=log_dir / "abconv.log",
        )
        if not ab_tree.is_file():
            raise RuntimeError(f"abconv did not produce {ab_tree}")
        t_evgen = time.monotonic() - t0

    result: Dict[str, Any] = {
        "id": sample_id,
        "category": sample["category"],
        "process": sample["process"],
        "generator": gen,
        "setting": setting,
        "abconv_preset": beam_cfg["abconv_preset"],
        "detector_compact": beam_cfg["detector_compact"],
        "evgen_events": evgen_events,
        "cross_section_pb": xsec_pb,
        "cross_section_err_pb": xsec_err_pb,
        "abconv_tree": str(ab_tree),
        "evgen_seconds": round(t_evgen, 2),
        "simreco_completed": False,
    }

    if do_simreco:
        t1 = time.monotonic()
        sim_n = min(simreco_events, evgen_events)
        full_file = full_dir / f"{sample_id}.0000.edm4hep.rnt.root"
        reco_file = reco_dir / f"{sample_id}.0000.eicrecon.edm4eic.rnt.root"
        npsim_script = f"""
set -euo pipefail
set --
source /opt/detector/epic-26.12.1/bin/thisepic.sh
COMPACT="${{DETECTOR_PATH}}/{beam_cfg['detector_compact']}"
test -f "$COMPACT"
npsim \\
  --random.seed {sample['seed']} \\
  --random.enableEventSeed \\
  --printLevel WARNING \\
  --filter.tracker 'edep0' \\
  --numberOfEvents {sim_n} \\
  --compactFile "$COMPACT" \\
  --outputFile "{full_file}" \\
  --runType batch \\
  --skipNEvents 0 \\
  --hepmc3.useHepMC3 true \\
  --physics.alternativeStableStatuses "1" \\
  --physics.alternativeDecayStatuses "2" \\
  --outputConfig.useRNTuple true \\
  --inputFiles "{ab_tree}" > "{log_dir / 'npsim.log'}" 2>&1
"""
        run_cmd(["bash", "-lc", npsim_script], cwd=sample_dir, log_path=log_dir / "npsim_driver.log")
        if not full_file.is_file():
            raise RuntimeError(f"npsim did not produce {full_file}")

        eicrecon_script = f"""
set -euo pipefail
set --
source /opt/detector/epic-26.12.1/bin/thisepic.sh
COMPACT="${{DETECTOR_PATH}}/{beam_cfg['detector_compact']}"
eicrecon \\
  -Pdd4hep:xml_files="$COMPACT" \\
  -Ppodio:output_file="{reco_file}" \\
  -Ppodio:output_backend=rntuple \\
  -Pjana:warmup_timeout=0 \\
  -Pjana:timeout=0 \\
  -Pnthreads={jana_threads} \\
  "{full_file}" > "{log_dir / 'eicrecon.log'}" 2>&1
"""
        with EICRECON_SEM:
            run_cmd(["bash", "-lc", eicrecon_script], cwd=sample_dir, log_path=log_dir / "eicrecon_driver.log")
        if not reco_file.is_file():
            raise RuntimeError(f"eicrecon did not produce {reco_file}")
        result.update(
            simreco_completed=True,
            simreco_events=sim_n,
            full_rntuple=str(full_file),
            reco_rntuple=str(reco_file),
            simreco_seconds=round(time.monotonic() - t1, 2),
        )

    meta_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(
        f"[OK] {sample_id}: sigma={xsec_pb:.6g} pb, evgen={evgen_events} ({result['evgen_seconds']}s)"
        + (f", simreco={result['simreco_events']} ({result['simreco_seconds']}s)" if do_simreco else ""),
        flush=True,
    )
    return result


def dispatch_via_docker(argv: List[str], image: str, cepgen_install: Path, work_root: Path) -> int:
    work_root.mkdir(parents=True, exist_ok=True)
    cepgen_root = cepgen_install.parent
    cmd = [
        "docker",
        "run",
        "--rm",
        "-u",
        f"{os.getuid()}:{os.getgid()}",
        "-e",
        "HOME=/tmp",
        "-v",
        f"{REPO_ROOT}:{REPO_ROOT}",
        "-v",
        f"{cepgen_root}:{cepgen_root}",
        "-w",
        str(REPO_ROOT),
        image,
        "python3",
        str(Path(__file__).resolve()),
        "--inside-container",
        *argv,
    ]
    return subprocess.call(cmd)


def main(argv: Optional[List[str]] = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inside-container", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--image", default=DEFAULT_IMAGE, help="Docker image tag when dispatching from host")
    parser.add_argument("--work-root", type=Path, default=DEFAULT_WORK_ROOT)
    parser.add_argument("--cepgen-install", type=Path, default=DEFAULT_CEPGEN_INSTALL)
    parser.add_argument("--sample", action="append", help="Specific sample ID(s) to run")
    parser.add_argument("--default-pilots", action="store_true", help="Run the 17 representative full-simreco pilots")
    parser.add_argument("--all-evgen", action="store_true", help="Run EVGEN+abconv across all 49 catalog samples")
    parser.add_argument("--evgen-events", type=int, default=500, help="Number of generator/abconv events per sample")
    parser.add_argument("--reuse-evgen", action="store_true", help="Reuse existing matching EVGEN+abconv outputs")
    parser.add_argument("--simreco", action="store_true", help="Also run 26.12.1 npsim + eicrecon RNTuple reconstruction")
    parser.add_argument("--simreco-events", type=int, default=40, help="Number of Geant4+EICrecon events per simreco pilot")
    parser.add_argument("--threads", type=int, default=2, help="JANA threads per eicrecon process")
    parser.add_argument("--jobs", type=int, default=1, help="Parallel sample workers inside container")
    args = parser.parse_args(raw_argv)

    materialize_cards()

    if not args.inside_container and not in_epic_container():
        forwarded = [a for a in raw_argv if a != "--inside-container"]
        return dispatch_via_docker(forwarded, args.image, args.cepgen_install.resolve(), args.work_root.resolve())

    catalog = {s["id"]: s for s in get_pilot_samples()}
    selected_ids: List[str] = []
    if args.sample:
        for sid in args.sample:
            if sid not in catalog:
                parser.error(f"Unknown sample ID: {sid}")
            selected_ids.append(sid)
    elif args.all_evgen:
        selected_ids = list(catalog.keys())
    elif args.default_pilots:
        selected_ids = list(DEFAULT_FULL_SIMRECO_PILOT_IDS)
    else:
        parser.error("Specify --sample <ID>, --default-pilots, or --all-evgen")

    work_root = args.work_root.resolve()
    cepgen_install = args.cepgen_install.resolve()
    build_helpers_in_container(work_root / "bin")

    results_by_id: Dict[str, Dict[str, Any]] = {}
    max_workers = max(1, int(args.jobs))
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        future_map = {}
        for sid in selected_ids:
            do_sr = args.simreco and (not args.all_evgen or sid in DEFAULT_FULL_SIMRECO_PILOT_IDS or bool(args.sample))
            fut = pool.submit(
                execute_sample_inside_container,
                sample=catalog[sid],
                work_root=work_root,
                evgen_events=args.evgen_events,
                simreco_events=args.simreco_events,
                do_simreco=do_sr,
                cepgen_install=cepgen_install,
                jana_threads=args.threads,
                reuse_evgen=args.reuse_evgen,
            )
            future_map[fut] = sid
        for fut in as_completed(future_map):
            sid = future_map[fut]
            results_by_id[sid] = fut.result()

    results = [results_by_id[sid] for sid in selected_ids]
    manifest_path = work_root / "run_manifest.json"
    manifest_path.write_text(json.dumps({"samples": results}, indent=2) + "\n", encoding="utf-8")
    print(f"Saved pilot manifest ({len(results)} samples) -> {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
