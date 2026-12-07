#!/usr/bin/env python3
"""Measure one chr1-only baseline at 10,000 reads and at the full input size."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import subprocess
import struct
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
PILOT2 = __name__ == "__main__" and sys.argv[1:] == ["--pilot-2"]
os.environ.setdefault("BENCH_OUTPUT", str(ROOT / ("pilot_2" if PILOT2 else "pilot_chr1_full")))
os.environ.setdefault("BENCH_REFERENCE", "reference/chr1/lrgasp_grch38_chr1.fasta.gz")
os.environ.setdefault("BENCH_ANNOTATION", "reference/chr1/lrgasp_gencode_v38_chr1.gtf.gz")
from common import C, LOG, OUT, P, call, dump, event, open_text, sha, tool, write_rows
from extract import extract
from jobs import commit_stage, guarded, mapping, timed
from preflight import check_space, resources

FULL = P["original"]
SMALL = ROOT / "data/pilot_10000.fastq.gz"
SAM = tool("samtools")
MM = tool("minimap2")
EXPECTED = {"small":10000, "full":2620316}


def time_stats(path):
    text = path.read_text()
    result = {key:float(re.search(r"^"+key+r"\s+([\d.]+)", text, re.M)[1])
              for key in ("real","user","sys")}
    result["peak_rss_bytes"] = int(re.search(r"^\s*(\d+)\s+maximum resident set size", text, re.M)[1])
    return result


def check_reference():
    n = 0
    digest = hashlib.md5()
    with open_text(P["reference"]) as f:
        if f.readline().split()[0] != ">chr1":
            raise ValueError("Expected chromosome 1")
        for line in f:
            if line.startswith(">"):
                raise ValueError("Unexpected additional chromosome")
            seq = line.strip().upper().encode()
            digest.update(seq)
            n += len(seq)
    if (n,digest.hexdigest()) != (248956422,"6aef897c3d6ff0c78aff06ac189178dd"):
        raise ValueError("chr1 reference identity mismatch")
    with open_text(P["annotation"]) as f:
        if {line.split("\t",1)[0] for line in f if not line.startswith("#")} != {"chr1"}:
            raise ValueError("Unexpected annotation contigs")


def map_bam(label, reads, identity, index, batch, warning_grace_s=0, *, m=40):
    bam = OUT / "bam" / f"{label}.bam"
    def build(tmp, bai):
        stamp = time.time_ns()
        mm_log = LOG / f"{label}.{stamp}.mapper.stderr"
        sort_log = LOG / f"{label}.{stamp}.sort.stderr"
        mm = mapping(index, reads, m)
        if batch:
            mm[1:1] = ["-K", batch]
        sort = [SAM, "sort", "-@", str(C["sort_threads"]), "-m", C["sort_memory"], "-o", str(tmp), "-"]
        def measured(args, log):
            return shlex.join(["/usr/bin/time", "-lp", *args])+" 2>"+shlex.quote(str(log))
        pipe = measured(mm,mm_log)+" | "+measured(sort,sort_log)
        start = time.monotonic()
        primary_log = guarded("map_"+label, ["/bin/bash", "-o", "pipefail", "-c", pipe], warning_grace_s=warning_grace_s)
        wall = time.monotonic()-start
        call([SAM,"quickcheck","-v",tmp])
        call([SAM,"index",tmp,bai])
        headers = call([SAM,"view","-H",tmp],capture_output=True,text=True).stdout.splitlines()
        sq = [x.split("\t") for x in headers if x.startswith("@SQ")]
        if len(sq)!=1 or "SN:chr1" not in sq[0] or "LN:248956422" not in sq[0]:
            raise ValueError("Unexpected BAM sequence dictionary")
        for cmd in ("flagstat","idxstats"):
            with (LOG/f"{label}.{cmd}.txt").open("w") as f:
                call([SAM,cmd,tmp],stdout=f)
        return dict(pipeline_wall_s=wall, mapper=time_stats(mm_log), sorter=time_stats(sort_log),
                    monitor_log=str(primary_log), mapper_log=str(mm_log), sorter_log=str(sort_log),
                    bam_bytes=tmp.stat().st_size,bai_bytes=bai.stat().st_size)
    rec = commit_stage("map_"+label,identity,[bam,bam.with_suffix(".bam.bai")],build)
    return bam,rec


def run():
    state = resources()
    check_space(state)
    check_reference()
    versions = {toolname:call([tool(toolname),flag],capture_output=True,text=True).stdout.splitlines()[0]
                for toolname,flag in [("minimap2","--version"),("samtools","--version"),("seqkit","version")]}
    inputs = {name:{"path":str(p),"bytes":p.stat().st_size,"sha256":sha(p)}
              for name,p in (("reference",P["reference"]),("annotation",P["annotation"]),("small",SMALL),("full",FULL))}
    if inputs["full"]["sha256"] != "42f11cce07770699d5a4ff073fecd9cb79a2fddd852a585b6867ee11e9a24008":
        raise ValueError("Full FASTQ checksum disagrees with verified ENCFF563QZR")
    if inputs["small"]["sha256"] != json.loads((ROOT/"logs/receipts/pilot_reads.json").read_text())["sha256"][SMALL.name]:
        raise ValueError("Pilot FASTQ checksum mismatch")
    batch = "" if PILOT2 else os.environ.get("BENCH_QUERY_BATCH","")
    dump(LOG/"provenance.json",dict(inputs=inputs,versions=versions,macOS=platform.platform(),python=sys.version,
                                    starting_resources=state,query_batch=batch or "preset default",expected_reads=EXPECTED,
                                    mapping_warning_grace_s=30 if PILOT2 else 0,swap_growth_limit_gib=C["max_swap_growth_gib"],
                                    disk_reserve_gib=C["disk_reserve_gib"], index_reused=PILOT2))
    index = OUT/"indices/chr1_k15_w5.mmi"
    def build_index(tmp):
        result = timed("index_chr1",[MM,"-x","splice:hq","-k",15,"-w",5,"-t",4,"-d",tmp,P["reference"]],True,30)
        with tmp.open("rb") as f:
            if struct.unpack("<4sii",f.read(12)) != (b"MMI\2",5,15):
                raise ValueError("Unexpected minimap2 index parameters")
        return result
    index_identity = [inputs["reference"]["sha256"],versions["minimap2"],15,5,4]
    if PILOT2:
        original_output = ROOT/"pilot_chr1_full"
        index = original_output/"indices"/index.name
        ix = json.loads((original_output/"logs/receipts/index_chr1.json").read_text())
        if ix["identity"] != index_identity or sha(index) != ix["sha256"][index.name]:
            raise ValueError("Cannot reuse chr1 index: identity or checksum mismatch")
        event(reused_index=str(index), sha256=ix["sha256"][index.name])
    else:
        ix = commit_stage("index_chr1",index_identity,[index],build_index)
    rows = []
    cohorts = [("full",FULL)] if PILOT2 else [("small",SMALL),("full",FULL)]
    for label,reads in cohorts:
        ident = [ix["sha256"], inputs[label]["sha256"],versions,40,C["strand_flag"],4,2,"256M",batch]
        bam,rec = map_bam(label,reads,ident,index,batch,warning_grace_s=30 if PILOT2 else 0)
        table = OUT/"metrics"/f"read_level.{label}.csv.gz"
        start = time.monotonic()
        def measure(tmp):
            result = extract(bam,reads,label,tmp,include_sirv=False)
            if result["summary"]["n_input"] != EXPECTED[label]:
                raise ValueError("Read count mismatch")
            result["metrics_extraction_wall_s"] = time.monotonic()-start
            return result
        met = commit_stage("metrics_"+label,[rec["sha256"], inputs["annotation"]["sha256"],inputs[label]["sha256"],
                          sha(ROOT/"src/extract.py")],[table],measure)["results"]
        row = dict(met["summary"],pipeline_s=rec["results"]["pipeline_wall_s"],
                   mapper_peak_rss_bytes=rec["results"]["mapper"]["peak_rss_bytes"],
                   sorter_peak_rss_bytes=rec["results"]["sorter"]["peak_rss_bytes"],
                   index_s=0 if PILOT2 else ix["results"]["wall_s"],
                   index_peak_rss_bytes="NA" if PILOT2 else ix["results"]["peak_ram_bytes"],
                   index_bytes=index.stat().st_size,bam_bytes=bam.stat().st_size,
                   bai_bytes=bam.with_suffix(".bam.bai").stat().st_size,per_read_table_bytes=table.stat().st_size,
                   metrics_extraction_s=met["metrics_extraction_wall_s"])
        row["reads_per_pipeline_s"]=row["n_input"]/row["pipeline_s"]
        rows.append(row)
        write_rows(OUT/"metrics/feasibility.csv",rows)
        write_rows(OUT/"metrics"/f"length_bins.{label}.csv",met["bins"])
        print(label, row["n_mapped"], "/",row["n_input"],"validated",flush=True)


if __name__=="__main__":
    LOG.mkdir(parents=True,exist_ok=True)
    with (LOG/".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        sampler = None
        try:
            if PILOT2:
                sampler = subprocess.Popen([sys.executable, str(ROOT/"scripts/chr1_live_usage.py")],
                    env=dict(os.environ, BENCH_OUTPUT=str(OUT), BENCH_MAPPER_INDEX=str(ROOT/"pilot_chr1_full/indices/chr1_k15_w5.mmi")))
            run()
        except Exception as exc:
            event(error=str(exc))
            sys.exit(str(exc))
        finally:
            if sampler is not None:
                sampler.terminate()
                sampler.wait()
            from chr1_resources import summarize
            if (LOG/"commands.jsonl").is_file():
                summarize()
