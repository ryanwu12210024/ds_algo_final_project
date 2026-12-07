import datetime
from importlib import metadata
import os
import platform
import re
import shutil
import subprocess
import sys

from common import C, CONFIG_PATH, LOG, NAMES, OUT, P, ROOT, URL, dump, open_text, sha, tool

GIB = 1024 ** 3


def probe(*args):
    p = subprocess.run(args, capture_output=True, text=True)
    return (p.stdout or p.stderr).strip()


def resources():
    swap = probe("sysctl", "-n", "vm.swapusage")
    pressure = probe("memory_pressure", "-Q")
    used = re.search(r"used\s*=\s*([\d.]+)M", swap)
    return {"disk_free_gib": shutil.disk_usage(OUT).free / GIB,
            "swap_used_gib": float(used[1]) / 1024 if used else None,
            "swap": swap, "memory_pressure": pressure,
            "pressure_level": probe("sysctl", "-n", "kern.memorystatus_vm_pressure_level")}


def check_space(state, new_index=False, *, allow_warning=False):
    minimum = C["disk_reserve_gib"] + (C["index_workspace_gib"] if new_index else 0)
    if state["disk_free_gib"] < minimum:
        raise RuntimeError(f"{OUT}: {state['disk_free_gib']:.1f} GiB available; "
                           f"{minimum} GiB requested for this stage. Set BENCH_OUTPUT to a scratch volume.")
    if state["pressure_level"] == "4" or (state["pressure_level"] == "2" and not allow_warning):
        raise RuntimeError("macOS reports elevated memory pressure. Retry when pressure is normal.")
    if state["swap_used_gib"] is None or state["pressure_level"] not in ("1", "2"):
        raise RuntimeError("Cannot read macOS swap/pressure counters. Run preflight in a local macOS terminal.")


def check_contigs():
    with open_text(P["reference"]) as f:
        contigs = {line[1:].split()[0] for line in f if line.startswith(">")}
    for key in ["annotation", "sirv_annotation"]:
        if not P[key].is_file():
            continue
        with open_text(P[key]) as f:
            seqs = {line.split("\t", 1)[0] for line in f if line.strip() and not line.startswith("#")}
        if not seqs or seqs - contigs:
            raise ValueError(f"{key}: missing or unmatched contigs: {sorted(seqs - contigs)[:10]}")
        if not any("SIRV" in s.upper() for s in seqs):
            raise ValueError(f"{key}: no SIRV contigs")
        if key == "annotation" and "chr1" not in seqs:
            raise ValueError("Combined GTF lacks chr1")
    return len(contigs)


def check():
    LOG.mkdir(parents=True, exist_ok=True)
    errors, versions, files = [], {}, {}
    for name, opt in [("minimap2", "--version"), ("samtools", "--version"), ("seqkit", "version")]:
        try:
            exe = tool(name)
            versions[name] = {"path": exe, "version": subprocess.check_output([exe, opt], text=True).splitlines()[0]}
        except (RuntimeError, subprocess.SubprocessError) as exc:
            errors.append(str(exc))
    for key, path in P.items():
        if key == "output":
            continue
        if path.is_file():
            files[key] = {"path": str(path), "bytes": path.stat().st_size, "sha256": sha(path)}
        elif key in ("reference", "annotation"):
            errors.append(f"Missing {key}: {path}. Download {URL}{NAMES[key]}")
        elif key == "original" and not any(P[k].is_file() for k in ("sample", "prior_sample")):
            errors.append("Missing reads: https://www.encodeproject.org/files/ENCFF563QZR/@@download/ENCFF563QZR.fastq.gz")
    ncontigs = None
    if "reference" in files and "annotation" in files:
        try:
            ncontigs = check_contigs()
        except (OSError, ValueError) as exc:
            errors.append(str(exc))
    state = resources()
    try:
        check_space(state, new_index=not (OUT / "indices/lrgasp_grch38_sirvs_k15_w5.mmi").exists())
    except RuntimeError as exc:
        errors.append(str(exc))
    if state["pressure_level"] in ("2","4") and not any("pressure" in s for s in errors):
        errors.append("macOS reports elevated memory pressure. Retry indexing at normal pressure.")
    packages = {}
    for name in ("numpy","pandas","scipy","matplotlib"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = None
    info = {"timestamp": datetime.datetime.now().astimezone().isoformat(), "config_sha256": sha(CONFIG_PATH),
            "platform": platform.platform(), "macOS": probe("sw_vers"), "shell": os.getenv("SHELL"),
            "packages": packages, "python": sys.version, "command": sys.argv, "versions": versions, "inputs": files,
            "resources": state, "contig_count": ncontigs, "strand_evidence":
            str(ROOT / "logs/encode_metadata.json"), "optional_sirv_gtf_present": "sirv_annotation" in files,
            "errors": errors}
    dump(LOG / "provenance.json", info)
    if errors:
        raise RuntimeError("\n".join(errors))
    return info
