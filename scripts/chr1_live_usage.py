#!/usr/bin/env python3
"""Sample the active full chr1 pipeline RSS and output disk footprint every 10 seconds."""
import csv
from datetime import datetime
import fcntl
import os
from pathlib import Path
import subprocess
import time

root = Path(os.environ.get("BENCH_OUTPUT", Path(__file__).resolve().parents[1]/"pilot_chr1_full"))
logs = root/"logs"


def footprints():
    ps = subprocess.check_output(["ps","-ax","-o","pid=,rss=,command="],text=True)
    mapper = sorter = 0
    for row in ps.splitlines():
        pid, rss, cmd = row.split(None, 2)
        executable = Path(cmd.split(" ",1)[0]).name
        if executable == "minimap2" and os.environ.get("BENCH_MAPPER_INDEX", str(root/"indices/chr1_k15_w5.mmi")) in cmd:
            mapper += int(rss)*1024
        if executable == "samtools" and " sort " in cmd and str(root/"bam") in cmd:
            sorter += int(rss)*1024
    allocated = 0
    for d, _, files in os.walk(root):
        for name in files:
            try:
                allocated += (Path(d)/name).stat().st_blocks*512
            except FileNotFoundError:
                pass
    return mapper,sorter,allocated


if __name__=="__main__":
    dest = logs/("live_usage."+str(time.time_ns())+".csv")
    with (logs/".lock").open() as lock, dest.open("x",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["time","mapper_rss_bytes","sorter_rss_bytes","pilot_output_allocated_bytes"])
        while True:
            try:
                fcntl.flock(lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
                break
            except BlockingIOError:
                pass
            writer.writerow([datetime.now().astimezone().isoformat(),*footprints()])
            f.flush()
            time.sleep(10)
