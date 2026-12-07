#!/bin/bash
# Extract exact chr1 records from the benchmark inputs. Keep original coordinates.
set -euo pipefail
cd "$(dirname "$0")/.."
fasta=${BENCH_REFERENCE:-reference/lrgasp_grch38_sirvs.fasta.gz}
gtf=${BENCH_ANNOTATION:-reference/lrgasp_gencode_v38_sirvs.gtf.gz}
dest=reference/chr1
mkdir -p "$dest"
work=$(mktemp -d "$dest/.extract.XXXXXX")
trap 'rm -r "$work"' EXIT
fa_name=lrgasp_grch38_chr1.fasta.gz
gtf_name=lrgasp_gencode_v38_chr1.gtf.gz
for name in "$fa_name" "$gtf_name"; do
    if [[ -e "$dest/$name" ]]; then
        echo "Output already exists: $dest/$name" >&2
        exit 1
    fi
done

gzip -dc "$fasta" | LC_ALL=C awk '/^>/ {keep = ($1 == ">chr1")} keep' | bgzip -c > "$work/$fa_name"
gzip -dc "$gtf" | LC_ALL=C awk -F '\t' '/^#/ || $1 == "chr1"' | bgzip -c > "$work/$gtf_name"

python3 - "$work/$fa_name" "$work/$gtf_name" <<'PY'
import gzip, hashlib, sys
digest = hashlib.md5()
bases = 0
with gzip.open(sys.argv[1], "rb") as fasta:
    if fasta.readline().split()[:1] != [b">chr1"]:
        sys.exit("Missing chr1 FASTA header")
    for line in fasta:
        seq = line.strip()
        if seq.startswith(b">"):
            sys.exit("Unexpected extra contig")
        digest.update(seq.upper())
        bases += len(seq)
if bases != 248956422 or digest.hexdigest() != "6aef897c3d6ff0c78aff06ac189178dd":
    sys.exit("Sequence disagrees with GRCh38 chr1 length or reference digest")
records = exons = 0
with gzip.open(sys.argv[2], "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[0] != "chr1" or not 1 <= int(fields[3]) <= int(fields[4]) <= bases:
            sys.exit("Invalid chr1 annotation record")
        records += 1
        exons += fields[2] == "exon"
if not exons:
    sys.exit("Missing chr1 exons")
print(f"Verified chr1: {bases:,} bases, {records:,} GTF records, {exons:,} exon records")
PY
ln "$work/$fa_name" "$dest/$fa_name"
ln "$work/$gtf_name" "$dest/$gtf_name"
