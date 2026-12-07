#!/usr/bin/env python3
"""Independent, resumable stages for the chr1-only, 262,032-read OAT experiment."""
import argparse
import fcntl
from functools import cache
import json
import os
from pathlib import Path
import platform
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
# A separate workspace and explicit inputs keep both feasibility pilots intact.
os.environ["BENCH_OUTPUT"] = os.environ.get("CHR1_WORK", str(ROOT/"chr1_10pct"))
os.environ["BENCH_REFERENCE"] = os.environ.get("CHR1_FASTA", "reference/chr1/lrgasp_grch38_chr1.fasta.gz")
os.environ["BENCH_ANNOTATION"] = os.environ.get("CHR1_GTF", "reference/chr1/lrgasp_gencode_v38_chr1.gtf.gz")
from chr1_full_pilot import check_reference, map_bam
from common import C, CONFIG_PATH, LOG, OUT, P, call, dump, event, read_lengths, sha, tool
from extract import extract
from jobs import commit_stage, index_for, mapping, parameters, timed, validate_design
from preflight import check_space, resources

READS = P["sample"]
N = C["sample_size"]
RUNS = C["run_ids"]
PRIOR = ROOT/"pilot_chr1_full"
MANIFEST = LOG/"provenance.json"
GRACE = 120


def receipt(label):
    return LOG/"receipts"/(label+".json")


def order(rep):
    rng = random.Random(C["seed"])
    for _ in range(rep):
        runs = list(RUNS)
        rng.shuffle(runs)
    return runs


def signature():
    files = {k: {"path": str(P[k]), "sha256": sha(P[k])} for k in ("sample","reference","annotation")}
    if files["sample"]["sha256"] != "066e580e6c2bf3a1764b06db486f0abcca6631b5f6040aa4073318a74aac6df3":
        raise ValueError("Selected FASTQ differs from the verified seed-42 sample for this project.")
    versions = {name: {"path":tool(name), "version":call([tool(name),opt],capture_output=True,
                text=True).stdout.splitlines()[0]} for name,opt in
                (("minimap2","--version"),("samtools","--version"),("seqkit","version"))}
    return dict(files=files, versions=versions, config_sha256=sha(CONFIG_PATH), input_reads=N,
                reference_scope="chr1", warning_grace_s=GRACE)


def check(info):
    # Check the actual analysis interpreter before committing to hours of timing.
    import numpy, pandas, scipy, matplotlib
    state = resources()
    check_space(state)
    check_reference()
    if len(read_lengths(READS)) != N:
        raise ValueError(f"Expected {N} distinct FASTQ read IDs")
    if MANIFEST.exists() and json.loads(MANIFEST.read_text())["signature"] != info:
        raise ValueError("Workspace belongs to different inputs, settings or tools. Use a new CHR1_WORK.")
    dump(MANIFEST, dict(signature=info, resources=state, macOS=platform.platform(), python=sys.version,
                        packages={p.__name__:p.__version__ for p in (numpy,pandas,scipy,matplotlib)}))
    print(f"Checked {N:,} unique reads and chr1 FASTA/GTF. {MANIFEST}")


def need(label, command):
    if not receipt(label).is_file():
        raise ValueError(f"Missing {label} receipt. Run: chr1 {command}")


def execute(args, info):
    @cache
    def index(k):
        if k == 15:
            path = PRIOR/"indices/chr1_k15_w5.mmi"
            saved = json.loads((PRIOR/"logs/receipts/index_chr1.json").read_text())
            expected = [info["files"]["reference"]["sha256"], info["versions"]["minimap2"]["version"],
                        15, C["w"], C["threads"]]
            if saved["identity"] != expected or sha(path) != saved["sha256"][path.name]:
                raise ValueError("Pilot k15 index identity or checksum mismatch.")
            return path,saved
        if args.stage != "index":
            need(f"index_k{k}",f"index {k}")
        return index_for(k,dict(inputs=info["files"],versions=info["versions"]),False,GRACE,"chr1")

    def map_identity(run):
        k,m = parameters(run)
        path,saved = index(k)
        argv = mapping(path,READS,m)
        return [argv,saved["sha256"],info["files"]["sample"]["sha256"],info["versions"],
                C["sort_threads"],C["sort_memory"]]

    @cache
    def bam(run):
        if args.stage != "map":
            need("map_"+run,"map "+run)
        k,m = parameters(run)
        return map_bam(run,READS,map_identity(run),index(k)[0],"",warning_grace_s=GRACE,m=m)

    @cache
    def metrics(run):
        if args.stage != "metrics":
            need("metrics_"+run,"metrics "+run)
        path,saved = bam(run)
        def build(tmp):
            data = extract(path,READS,run,tmp,include_sirv=False)
            if data["summary"]["n_input"] != N:
                raise ValueError("FASTQ denominator mismatch")
            return data
        return commit_stage("metrics_"+run,[saved["sha256"],info["files"]["sample"]["sha256"],
                            info["files"]["annotation"]["sha256"],sha(ROOT/"src/extract.py")],
                            [OUT/"metrics"/f"read_level.{run}.csv.gz"],build)["results"]

    def timing(run, rep):
        tag = f"time_{rep}_{run}"
        if args.stage != "time":
            need(tag, f"time {rep}")
        argv = map_identity(run)[0]
        def build(tmp):
            stats = timed(tag,argv,warning_grace_s=GRACE)
            if stats["wall_s"] <= 0:
                raise ValueError("Invalid mapping-only time")
            stats.update(run_id=run,repetition=rep,reads_per_s=N/stats["wall_s"])
            dump(tmp,stats)
            return stats
        return commit_stage(tag,[map_identity(run),rep],[LOG/"timings"/(tag+".json")],build)["results"]

    if args.stage == "index":
        path,saved = index(args.k)
        print(f"{path}  build {saved['results']['wall_s']} s; peak RSS {saved['results']['peak_ram_bytes']} bytes")
    elif args.stage == "map":
        path,saved = bam(args.run)
        r = saved["results"]
        print(f"{path}  map + sort {r['pipeline_wall_s']:.1f} s; mapper peak RSS {r['mapper']['peak_rss_bytes']} bytes")
    elif args.stage == "metrics":
        print(json.dumps(metrics(args.run)["summary"],indent=2))
    elif args.stage == "time":
        for run in order(args.rep):
            need("metrics_"+run,"metrics "+run)
        for run in order(args.rep):
            already = receipt(f"time_{args.rep}_{run}").is_file()
            r = timing(run,args.rep)
            print(f"Block {args.rep} {run}: {r['wall_s']} s",flush=True)
            if args.one and not already:
                break
    elif args.stage == "analyze":
        from analysis import analyze,publish
        results = {r:metrics(r) for r in RUNS}
        trials = {r:[timing(r,i) for i in range(1,6)] for r in RUNS}
        publish(results,trials,{k:index(k) for k in C["k_values"]},N)
        analyze()
        print(OUT/"metrics/benchmark_summary.csv",OUT/"figures",sep="\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="stage",required=True)
    for cmd in ("check","status","analyze","order"):
        sub.add_parser(cmd)
    sub.add_parser("index").add_argument("k",type=int,choices=C["k_values"])
    for cmd in ("map","metrics"):
        sub.add_parser(cmd).add_argument("run",choices=RUNS)
    timer = sub.add_parser("time")
    timer.add_argument("rep",type=int,choices=range(1,6))
    timer.add_argument("--one",action="store_true",help="Stop after one new timing")
    args = p.parse_args()
    validate_design()
    if args.stage=="order":
        for i in range(1,6):
            print(i,*order(i))
        return
    if args.stage=="status":
        print(f"Workspace: {OUT}\nRecorded checkpoints (hashes verified when used)")
        for run in RUNS:
            trials = sum(receipt(f"time_{i}_{run}").is_file() for i in range(1,6))
            print(f"{run:10} map={int(receipt('map_'+run).is_file())} metrics={int(receipt('metrics_'+run).is_file())} timings={trials}/5")
        return
    if OUT in {ROOT,PRIOR,ROOT/"pilot_2"}:
        raise ValueError("Choose a dedicated output directory with CHR1_WORK.")
    LOG.mkdir(parents=True,exist_ok=True)
    with (LOG/".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        info = signature()
        if args.stage=="check":
            check(info)
        else:
            if not MANIFEST.exists() or json.loads(MANIFEST.read_text())["signature"] != info:
                raise ValueError("Run chr1 check in this workspace; inputs and versions must match.")
            execute(args,info)


if __name__=="__main__":
    try:
        main()
    except (OSError,ValueError,RuntimeError) as exc:
        print(exc,file=sys.stderr)
        sys.exit(1)
