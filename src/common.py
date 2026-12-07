import csv
from bisect import bisect_right
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = Path(os.getenv("BENCH_CONFIG", ROOT / "config.yaml"))
C = json.loads(CONFIG_PATH.read_text())
P = {k: (ROOT / os.getenv("BENCH_" + k.upper(), v)).resolve() for k, v in C["paths"].items()}
OUT = P["output"]
LOG = OUT / "logs"
URL = "https://cgl.gi.ucsc.edu/data/LRGASP/data/references/"
NAMES = {"reference": "lrgasp_grch38_sirvs.fasta.gz", "annotation": "lrgasp_gencode_v38_sirvs.gtf.gz",
         "sirv_annotation": "lrgasp_sirvs4.gtf.gz"}
NA = "NA"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
        json.dump(obj, f, indent=2)
        f.write("\n")
    os.replace(f.name, path)


def tool(name):
    found = shutil.which(name)
    if not found:
        local = Path.home() / "miniconda3/bin" / name
        if local.is_file():
            found = str(local)
    if not found:
        raise RuntimeError(f"Missing executable: {name}")
    return found


def event(**fields):
    LOG.mkdir(parents=True, exist_ok=True)
    with (LOG / "commands.jsonl").open("a") as f:
        print(json.dumps(dict(time=datetime.datetime.now().astimezone().isoformat(), **fields), default=str), file=f)


def call(args, **kw):
    args = list(map(str, args))
    event(argv=args)
    cp = subprocess.run(args, **kw)
    event(argv=args, returncode=cp.returncode)
    cp.check_returncode()
    return cp


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


BINS = ("<1000", "1000-2999", "3000-4999", ">=5000")


def length_bin(length):
    return bisect_right((1000, 3000, 5000), length)


def write_rows(path, rows):
    rows = iter(rows)
    first = next(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", newline="", dir=path.parent, delete=False) as f:
        writer = csv.DictWriter(f, fieldnames=first.keys())
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)
    os.replace(f.name, path)


def sample_stats(path):
    kit = tool("seqkit")
    data = call([kit, "stats", "-a", "-T", path], capture_output=True, text=True).stdout
    return next(csv.DictReader(data.splitlines(), delimiter="\t"))


def read_lengths(path):
    args = [tool("seqkit"), "fx2tab", "-i", "-n", "-l", str(path)]
    event(argv=args)
    lengths = {}
    with subprocess.Popen(args, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            name, length = line.rstrip("\n").split("\t")
            if name in lengths:
                proc.kill()
                raise ValueError(f"Duplicate read ID in {path}: {name}")
            lengths[name] = int(length)
        rc = proc.wait()
        event(argv=args, returncode=rc)
        if rc:
            raise RuntimeError(f"seqkit fx2tab exited {rc}: {path}")
    return lengths


def select_sample():
    original, sample, prior = (P[k] for k in ("original", "sample", "prior_sample"))
    evidence = {}
    selected = None
    for candidate in dict.fromkeys((sample, prior)):
        if candidate.is_file():
            stats = sample_stats(candidate)
            evidence[str(candidate)] = {"stats": stats, "sha256": sha(candidate)}
            if int(stats["num_seqs"]) == C["sample_size"]:
                selected = candidate
                break
    if selected is None:
        if sample.exists():
            raise RuntimeError(f"Existing {sample} has wrong count. Set BENCH_SAMPLE to a new path.")
        if not original.is_file():
            raise RuntimeError("Missing FASTQ: https://www.encodeproject.org/files/ENCFF563QZR/@@download/ENCFF563QZR.fastq.gz")
        if sample.suffix != ".gz":
            raise ValueError("Use a new .fastq.gz path for sample creation")
        sample.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=sample.parent) as work:
            tmp = Path(work) / "sample.fastq.gz"
            call([tool("seqkit"), "sample2", "-n", C["sample_size"], "-2", "-s", C["seed"], original, "-o", tmp])
            stats = sample_stats(tmp)
            if int(stats["num_seqs"]) != C["sample_size"]:
                raise ValueError(f"Sampling failed: {stats}")
            lengths = read_lengths(tmp)
            if len(lengths) != C["sample_size"]:
                raise ValueError("Sample ID count mismatch")
            os.link(tmp, sample)
        evidence[str(sample)] = {"stats": stats, "sha256": sha(sample), "created_with_seed": C["seed"]}
        selected = sample
    else:
        lengths = read_lengths(selected)
    if len(lengths) != C["sample_size"]:
        raise ValueError("Wrong number of unique sample IDs")
    manifest = LOG / "sample.json"
    if manifest.is_file():
        old = json.loads(manifest.read_text())
        for k, v in old["candidates"].items():
            if k not in evidence:
                evidence[k] = v
            elif v.get("sha256") == evidence[k]["sha256"] and "created_with_seed" in v:
                evidence[k]["created_with_seed"] = v["created_with_seed"]
    dump(manifest, {"selected": str(selected), "unique_ids": len(lengths), "candidates": evidence})
    counts = [0] * len(BINS)
    for length in lengths.values():
        counts[length_bin(length)] += 1
    write_rows(OUT / "metrics/input_length_bins.csv",
               (dict(length_bin=b, n_input=n) for b,n in zip(BINS, counts)))
    return selected
