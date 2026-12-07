#!/usr/bin/env python3
"""Summarize every monitored attempt recorded by the chr1 feasibility pilot."""
import csv
import json
import os
import re
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("BENCH_OUTPUT", ROOT / "pilot_chr1_full"))
LOG = OUT / "logs"
metrics = OUT / "metrics"


def summarize():
    # The live sampler may start after the first accepted resource reading.
    # Report coverage so sampled peaks can be distinguished from process high-water marks.
    live = []
    for path in sorted(LOG.glob("live_usage.*.csv")):
        with path.open() as f:
            live.extend(row for row in csv.DictReader(f) if row.get("pilot_output_allocated_bytes"))
    stages = []
    for line in (LOG/"commands.jsonl").read_text().splitlines():
        rec = json.loads(line)
        if "starting_resources" in rec:
            name = Path(rec["stderr"]).name.split(".")[0]
            stages.append(dict(stage=name, start=rec["time"], readings=[rec["starting_resources"]],
                               finished="", outcome="running", log=rec["stderr"]))
        elif stages and rec.get("job")==stages[-1]["stage"]:
            stage = stages[-1]
            if "resources" in rec:
                stage["readings"].append(rec["resources"])
            if "returncode" in rec:
                stage.update(finished=rec["time"],outcome="completed" if rec["returncode"]==0 else "interrupted")
    result = []
    for stage in stages:
        states=stage["readings"]
        swap=[r["swap_used_gib"] for r in states]
        disk=[r["disk_free_gib"] for r in states]
        levels=[r["pressure_level"] for r in states]
        samples = [r for r in live if stage["start"] <= r["time"] and
                   (not stage["finished"] or r["time"] <= stage["finished"])]
        elapsed=(datetime.fromisoformat(stage["finished"])-datetime.fromisoformat(stage["start"])).total_seconds() if stage["finished"] else None
        result.append(dict(stage=stage["stage"],started=stage["start"],outcome=stage["outcome"],wall_clock_s=elapsed,
                           readings=len(states),normal_samples=levels.count("1"),warning_samples=levels.count("2"),
                           critical_samples=levels.count("4"),swap_start_gib=swap[0],swap_max_gib=max(swap),
                           swap_end_gib=swap[-1],max_swap_growth_gib=max(swap)-swap[0],
                           disk_start_free_gib=disk[0],disk_min_free_gib=min(disk),disk_end_free_gib=disk[-1],
                           live_samples=len(samples),first_live_sample=samples[0]["time"] if samples else "",
                           last_live_sample=samples[-1]["time"] if samples else "",
                           max_sampled_mapper_plus_sorter_rss_bytes=max(
                               (int(r["mapper_rss_bytes"])+int(r["sorter_rss_bytes"]) for r in samples),default=None),
                           max_sampled_pilot_output_allocated_bytes=max(
                               (int(r["pilot_output_allocated_bytes"]) for r in samples),default=None),
                           log=stage["log"]))
    if result:
        metrics.mkdir(exist_ok=True)
        tmp=metrics/"resource_summary.csv.tmp"
        with tmp.open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=result[0].keys())
            w.writeheader()
            w.writerows(result)
        tmp.replace(metrics/"resource_summary.csv")
        provenance_path = LOG/"provenance.json"
        if provenance_path.is_file():
            provenance = json.loads(provenance_path.read_text())
            if provenance.get("index_reused") and result[-1]["stage"] == "map_full":
                pilot2_report(result[-1], provenance)


def pilot2_report(stage, provenance):
    mapper_log = max(LOG.glob("full.*.mapper.stderr"), key=lambda p: p.stat().st_mtime_ns)
    counts = [int(v) for v in re.findall(r"mapped (\d+) sequences", mapper_log.read_text())]
    n = provenance["expected_reads"]["full"]
    report = dict(pilot="Pilot 2", reference="GRCh38 chr1 only", reference_bases=248956422,
                  input_reads=n, query_batch=provenance["query_batch"], index_reused=True,
                  mapper_settings="-ax splice:hq -ub -m 40 -t 4, index k15 w5",
                  stages=[stage], completed_batches=len(counts), reads_in_completed_batches=sum(counts),
                  completed_batch_fraction=sum(counts)/n, validated_full_bam=False,
                  validated_mapping_rate=None, validated_full_runtime_s=None,
                  mapper_peak_rss_bytes=None, sorter_peak_rss_bytes=None)
    errors = [item["error"] for line in (LOG/"commands.jsonl").read_text().splitlines()
              if "error" in (item := json.loads(line)) and item["time"] >= stage["started"]]
    if errors:
        report["stop_reason"] = errors[-1]
    if stage["outcome"] == "completed" and (metrics/"feasibility.csv").is_file():
        with (metrics/"feasibility.csv").open() as f:
            row = next(r for r in csv.DictReader(f) if r["run_id"] == "full")
        report.update(validated_full_bam=True, validated_mapping_rate=float(row["mapping_rate"]),
                      validated_full_runtime_s=float(row["pipeline_s"]),
                      mapped_primary_reads=int(row["n_mapped"]), reads_per_s=float(row["reads_per_pipeline_s"]),
                      mapper_peak_rss_bytes=int(row["mapper_peak_rss_bytes"]),
                      sorter_peak_rss_bytes=int(row["sorter_peak_rss_bytes"]),
                      bam_bytes=int(row["bam_bytes"]), bai_bytes=int(row["bai_bytes"]),
                      human_junction_matches=int(row["junctions_matched"]),
                      human_junction_observations=int(row["junctions_total"]))
    tmp = metrics/"performance.json.tmp"
    tmp.write_text(json.dumps(report,indent=2)+"\n")
    tmp.replace(metrics/"performance.json")


if __name__ == "__main__":
    summarize()
