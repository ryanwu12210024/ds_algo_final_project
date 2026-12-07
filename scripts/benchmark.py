#!/usr/bin/env python3
import argparse
import fcntl
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from common import C, LOG, OUT, event, select_sample
from jobs import parameters, pilot_reads, run_all, validate_design
from preflight import check


def status_table():
    from analysis import M, REQUIRED
    from common import NA, write_rows
    # Preserve measured results when a subsequent preflight fails.
    if (M/"benchmark_summary.csv").exists():
        return
    n = NA
    if (LOG/"sample.json").is_file():
        manifest = json.loads((LOG/"sample.json").read_text())
        selected = Path(manifest["selected"])
        info = json.loads((LOG/"provenance.json").read_text())
        if any(v["path"] == str(selected) and v["sha256"] == manifest["candidates"][str(selected)]["sha256"]
               for v in info["inputs"].values()):
            n = manifest["unique_ids"]
    rows = []
    for run in C["run_ids"]:
        k,m = parameters(run)
        row = dict(run_id=run,k=k,m=m,w=C["w"],**dict.fromkeys(REQUIRED, NA))
        row.update(n_input=n, status="blocked_preflight")
        rows.append(row)
    write_rows(M/"benchmark_summary.csv",rows)


def main():
    p = argparse.ArgumentParser(description="LRGASP WTC11 splice-aware minimap2 benchmark (macOS)")
    p.add_argument("stage", nargs="?", choices=("check","subset","prepare-pilot","run","analyze"), default="run")
    p.add_argument("--dry-run", action="store_true", help="Show the exact design without writing outputs")
    p.add_argument("--pilot", action="store_true", help="Stop after validating the 10,000-read pilot")
    p.add_argument("--index-warning-grace", action="store_true",
                   help="During pilot index construction, allow up to 30 seconds of continuous warning pressure")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--resume", action="store_true", help="Verify receipts and skip completed jobs (default)")
    mode.add_argument("--force", action="store_true", help="Rebuild derived run outputs")
    args = p.parse_args()
    if args.index_warning_grace and (args.stage != "run" or not args.pilot):
        p.error("--index-warning-grace requires run --pilot")
    validate_design()
    if args.dry_run:
        print("Pilot: 10000 reads on the k15 full-reference index")
        for run in C["run_ids"]:
            k,m = parameters(run)
            print(f"{run}: k={k} w=5 index; -ax splice:hq -ub -m {m} -t {C['threads']}")
        print("5 shuffled timing blocks, 45 mapping-only timings")
        return
    LOG.mkdir(parents=True, exist_ok=True)
    with (LOG/".benchmark.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Another benchmark is active under {OUT}")
        if args.stage in ("subset","prepare-pilot"):
            selected = select_sample()
            print(selected)
            if args.stage=="prepare-pilot":
                manifest = json.loads((LOG/"sample.json").read_text())
                print(pilot_reads(selected,manifest["candidates"][str(selected)]["sha256"])[0])
        elif args.stage=="analyze":
            from analysis import analyze
            analyze(args.force)
        else:
            try:
                info = check()
            except RuntimeError:
                status_table()
                raise
            if args.stage=="run":
                run_all(info, args.pilot, args.force, args.index_warning_grace)
            else:
                print("Preflight passed")

if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError) as exc:
        event(error=str(exc))
        sys.exit(str(exc))
