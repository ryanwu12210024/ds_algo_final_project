import contextlib
import json
import os
from pathlib import Path
import random
import re
import shlex
import signal
import struct
import subprocess
import tempfile
import time

from common import C, LOG, OUT, P, call, dump, event, read_lengths, select_sample, sha, tool
from extract import extract
from preflight import check_space, resources


def commit_stage(name, identity, paths, build, force=False):
    """Publish only validated files, then commit their hashes as a resume receipt."""
    receipt = LOG / "receipts" / (name + ".json")
    if set(p.resolve() for p in paths) & {p for k, p in P.items() if k != "output"}:
        raise ValueError("Output path collides with an input")
    if not force and (receipt.exists() or any(p.exists() for p in paths)):
        if receipt.is_file():
            saved = json.loads(receipt.read_text())
            if identity == saved["identity"] and all(p.is_file() and sha(p) == saved["sha256"].get(p.name) for p in paths):
                return saved
        raise RuntimeError(f"Unverified or stale output for {name}. Inspect before using --force.")
    for p in paths:
        p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=paths[0].parent) as folder:
        temps = [Path(folder) / p.name for p in paths]
        results = build(*temps)
        hashes = {p.name: sha(p) for p in temps}
        for tmp, dest in zip(temps, paths):
            os.replace(tmp, dest)
    saved = dict(identity=identity, sha256=hashes, results=results)
    dump(receipt, saved)
    return saved


def guarded(name, cmd, new_index=False, warning_grace_s=0):
    state = resources()
    check_space(state, new_index)
    stamp = time.time_ns()
    log = LOG / f"{name}.{stamp}.stderr"
    event(argv=cmd, stderr=log, warning_grace_s=warning_grace_s, starting_resources=state)
    warning_since = None
    with log.open("wb") as f, subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=f, start_new_session=True) as p:
        try:
            while True:
                try:
                    rc = p.wait(timeout=2 if warning_grace_s else 10)
                    break
                except subprocess.TimeoutExpired:
                    now = resources()
                    event(job=name, resources=now)
                    check_space(now, allow_warning=bool(warning_grace_s))
                    if now["pressure_level"] == "2":
                        observed = time.monotonic()
                        if warning_since is None:
                            warning_since = observed
                        if observed - warning_since >= warning_grace_s:
                            raise RuntimeError(f"{name}: memory pressure remained elevated for {warning_grace_s} seconds")
                    else:
                        warning_since = None
                    if now["swap_used_gib"] - state["swap_used_gib"] > C["max_swap_growth_gib"]:
                        raise RuntimeError(f"{name}: swap growth exceeded configured limit")
        except BaseException:
            with contextlib.suppress(ProcessLookupError):
                os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            event(job=name, returncode=p.returncode, interrupted=True)
            raise
    event(job=name, returncode=rc, resources=resources())
    if rc:
        raise RuntimeError(f"{name} exited {rc}. See {log}")
    return log


def timed(name, args, new_index=False, warning_grace_s=30):
    log = guarded(name, ["/usr/bin/time", "-lp", *map(str, args)], new_index, warning_grace_s)
    data = log.read_text()
    real = re.search(r"^real\s+([\d.]+)", data, re.M)
    rss = re.search(r"^\s*(\d+)\s+maximum resident set size", data, re.M)
    if not (real and rss):
        raise RuntimeError(f"Missing macOS time -lp measurement: {log}")
    return {"wall_s": float(real[1]), "peak_ram_bytes": int(rss[1]), "log": str(log)}


def validate_design():
    expected = {"k15_m"+str(m) for m in (20,40,80,160,320,640)} | {"k"+str(k)+"_m40" for k in (13,15,17,19)}
    if (set(C["run_ids"]) != expected or len(C["run_ids"]) != 9 or C["baseline"] != "k15_m40"
        or C["w"] != 5 or C["strand_flag"] != "-ub" or C["preset"] != "splice:hq"
        or C["k_values"] != [13,15,17,19] or C["m_values"] != [20,40,80,160,320,640]
        or C["sample_size"] != 262032 or C["pilot_size"] != 10000 or C["seed"] != 42
        or C["timing_repetitions"] != 5 or C["bootstrap_repetitions"] < 1000):
        raise ValueError("Configuration disagrees with the specified benchmark")


def pilot_reads(sample, sample_sha, force=False):
    path = OUT / "data/pilot_10000.fastq.gz"
    def build(tmp):
        call([tool("seqkit"), "sample2", "-2", "-n", C["pilot_size"], "-s", C["seed"], sample, "-o", tmp])
        if len(read_lengths(tmp)) != C["pilot_size"]:
            raise ValueError("Pilot ID/count validation failed")
    receipt = commit_stage("pilot_reads", [sample_sha, C["pilot_size"], C["seed"], tool("seqkit")], [path], build, force)
    return path, receipt["sha256"][path.name]


def parameters(run):
    return tuple(map(int, re.fullmatch(r"k(\d+)_m(\d+)", run).groups()))


def index_for(k, info, force, warning_grace_s=0, reference_label="lrgasp_grch38_sirvs"):
    index = OUT / f"indices/{reference_label}_k{k}_w5.mmi"
    name = f"index_k{k}"
    def build(tmp):
        args = [tool("minimap2"), "-x", C["preset"], "-k", k, "-w", C["w"], "-t", C["threads"], "-d", tmp, P["reference"]]
        result = timed(name, args, True, warning_grace_s)
        with tmp.open("rb") as f:
            magic, win, stored_k = struct.unpack("<4sii", f.read(12))
        if (magic, win, stored_k) != (b"MMI\2", C["w"], k):
            raise ValueError(f"Unexpected MMI header for {name}")
        return dict(**result, stored_k=stored_k, stored_w=win)
    ident = [info["inputs"]["reference"]["sha256"], info["versions"]["minimap2"], C["preset"], k, C["w"], C["threads"]]
    return index, commit_stage(name, ident, [index], build, force)


def mapping(index, reads, m):
    return list(map(str, [tool("minimap2"), "-ax", C["preset"], C["strand_flag"], "-m", m, "-t", C["threads"], index, reads]))


def run_alignment(name, args, identity, reads, ann_identity, force):
    bam = OUT / "bam" / (name + ".bam")
    bai = bam.with_suffix(".bam.bai")
    sam = tool("samtools")
    def build(tmp, tmp_index):
        sort = [sam, "sort", "-@", str(C["sort_threads"]), "-m", C["sort_memory"], "-o", str(tmp), "-"]
        guarded(name, ["/bin/bash", "-o", "pipefail", "-c", shlex.join(args) + " | " + shlex.join(sort) +
                 '\ncodes=("${PIPESTATUS[@]}")\necho "minimap2=${codes[0]} samtools_sort=${codes[1]}" >&2\n(( codes[0] == 0 && codes[1] == 0 ))'])
        call([sam, "quickcheck", "-v", tmp])
        call([sam, "index", tmp, tmp_index])
        for cmd in ("flagstat", "idxstats"):
            with (LOG / f"{name}.{cmd}.{time.time_ns()}.txt").open("w") as f:
                call([sam, cmd, tmp], stdout=f)
    result = commit_stage(name, identity, [bam,bai], build, force)
    call([sam, "quickcheck", "-v", bam])
    metrics = OUT / "metrics" / ("read_level." + name + ".csv.gz")
    def measure(tmp):
        return extract(bam, reads, name, tmp)
    return commit_stage("metrics_"+name, [result["sha256"], identity, ann_identity, sha(Path(__file__).with_name("extract.py"))],
                        [metrics], measure, force)["results"]


def run_all(info, pilot_only, force, pilot_index_grace=False):
    validate_design()
    sample = select_sample()
    sample_sha = sha(sample)
    pilot, pilot_sha = pilot_reads(sample, sample_sha, force)
    annotation_key = [info["inputs"][key]["sha256"] for key in ("annotation","sirv_annotation") if key in info["inputs"]]
    index_cache = {}
    args_by_run, timings, results = {}, {}, {}
    rows = C["run_ids"]
    for name in ["pilot", *rows]:
        k, m = parameters(C["baseline"] if name == "pilot" else name)
        if k not in index_cache:
            grace = 30 if name == "pilot" and pilot_index_grace else 0
            index_cache[k] = index_for(k, info, force, grace)
        index, receipt = index_cache[k]
        reads, digest = (pilot, pilot_sha) if name == "pilot" else (sample, sample_sha)
        args = mapping(index, reads, m)
        ident = [args, digest, receipt["sha256"], info["versions"], C["sort_threads"], C["sort_memory"]]
        data = run_alignment(name, args, ident, reads, annotation_key, force)
        if name == "pilot":
            if pilot_only:
                return
            from analysis import publish, analyze
            continue
        results[name] = data
        args_by_run[name] = (args, ident)
        # Keep a prior completed summary intact while validating resumed artifacts.
        if not (LOG / "receipts/analysis.json").exists():
            publish(results, timings, index_cache, len_input=C["sample_size"])
    rng = random.Random(C["seed"])
    for rep in range(1, C["timing_repetitions"]+1):
        order = list(rows)
        rng.shuffle(order)
        for name in order:
            args, ident = args_by_run[name]
            label = f"time_{rep}_{name}"
            path = LOG / "timings" / (label + ".json")
            def measure(tmp):
                r = timed(label, args)
                if r["wall_s"] <= 0:
                    raise ValueError(f"Invalid wall time: {r}")
                r.update(run_id=name, repetition=rep, reads_per_s=C["sample_size"]/r["wall_s"])
                dump(tmp, r)
                return r
            r = commit_stage(label, [ident, rep], [path], measure, force)["results"]
            timings.setdefault(name, []).append(r)
    publish(results, timings, index_cache, len_input=C["sample_size"])
    analyze(force)
