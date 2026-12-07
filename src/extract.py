"""Extract validated read-level measurements from a single coordinate-sorted BAM."""
from collections import Counter, defaultdict
import csv
import gzip
import re
import statistics
import subprocess

from common import BINS, length_bin, NA, P, call, event, open_text, read_lengths, tool

EXON_TX = re.compile(r'(?:^|;\s*)\s*transcript_id\s+"([^"]+)"')
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
HEADER = ("read_id", "run_id", "read_length", "mapped", "aligned_fraction", "reference_name",
          "MAPQ", "group", "junctions", "matched", "genomic_strand")


def group(chrom):
    name = chrom.upper().removeprefix("CHR")
    if name.startswith("SIRV"):
        return "sirv"
    if name.startswith("ERCC") or name in {"EBV", "NC_007605"}:
        return "other"
    return "human"


def annotation(*, include_sirv=True):
    introns = defaultdict(set)
    # All exons of an annotated transcript are needed even when the GTF is unsorted.
    for key in (["annotation", "sirv_annotation"] if include_sirv else ["annotation"]):
        dedicated = include_sirv and P["sirv_annotation"].is_file()
        if key == "sirv_annotation" and not dedicated:
            continue
        transcripts = defaultdict(list)
        with open_text(P[key]) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                chrom, _, kind, start, end, _, strand, _, attrs = line.rstrip().split("\t")
                if kind != "exon" or group(chrom) == "other":
                    continue
                if dedicated and (group(chrom) == "sirv") != (key == "sirv_annotation"):
                    continue
                tx = EXON_TX.search(attrs)
                if not tx:
                    raise ValueError(f"Exon lacks transcript_id in {P[key]}")
                transcripts[chrom, strand, tx[1]].append((int(start), int(end)))
        for (chrom, strand, _), exons in transcripts.items():
            exons.sort()
            for (_, end), (start, _) in zip(exons, exons[1:]):
                if start > end + 1:
                    introns[chrom, end, start - 1].add(strand)  # 0-based, half-open
    if not any(group(chrom) == "human" for chrom, _, _ in introns):
        raise ValueError("No human annotation introns")
    if include_sirv and not any(group(chrom) == "sirv" for chrom, _, _ in introns):
        raise ValueError("No SIRV annotation introns")
    return introns


def measure(fields, length, catalog):
    flag, chrom = int(fields[1]), fields[2]
    if flag & 4:
        return 0, 0.0, NA, NA, "unmapped", 0, 0, "."
    cigar, pos = fields[5], int(fields[3]) - 1
    strand = next((v[-1] for v in fields[11:] if v in ("ts:A:+", "ts:A:-")), ".")
    if flag & 16 and strand != ".":
        strand = "+" if strand == "-" else "-"
    aligned = clipped = observed = matched = consumed = 0
    for item in CIGAR.finditer(cigar):
        n, op = int(item[1]), item[2]
        consumed += len(item[0])
        if op in "MI=X":
            aligned += n
        if op in "SH":
            clipped += n
        if op == "N":
            observed += 1
            strands = catalog.get((chrom, pos, pos + n), ())
            matched += bool(strands) if strand == "." else strand in strands
        if op in "MDN=X":
            pos += n
    if consumed != len(cigar) or aligned + clipped != length or aligned == 0:
        raise ValueError(f"CIGAR/FASTQ length disagreement for {fields[0]}: {cigar}, {length}")
    return 1, aligned / length, chrom, int(fields[4]), group(chrom), observed, matched, strand


def extract(bam, reads, run_id, table, *, include_sirv=True):
    lengths = read_lengths(reads)
    n_input = len(lengths)
    catalog = annotation(include_sirv=include_sirv)
    args = [tool("samtools"), "view", "-F", "0x900", str(bam)]
    event(argv=args)
    fractions = [[] for _ in BINS]
    mapped_bins = [0] * len(BINS)
    counts, mapq = Counter(), Counter()
    with gzip.open(table, "wt", newline="", compresslevel=3) as f, subprocess.Popen(
            args, stdout=subprocess.PIPE, text=True) as proc:
        writer = csv.writer(f)
        writer.writerow(HEADER)
        try:
            for line in proc.stdout:
                fields = line.rstrip("\n").split("\t")
                name = fields[0]
                if name not in lengths:
                    raise ValueError(f"Unexpected or duplicate primary read: {name}")
                length = lengths.pop(name)
                values = measure(fields, length, catalog)
                mapped, frac, _, mq, subset, nj, nm, strand = values
                writer.writerow((name, run_id, length, *values))
                b = length_bin(length)
                fractions[b].append(frac)
                mapped_bins[b] += mapped
                counts[subset, "reads"] += 1
                counts[subset, "spliced"] += nj > 0
                counts[subset, "total"] += nj
                counts[subset, "matched"] += nm
                counts["unknown_strand"] += nj if strand == "." else 0
                if mapped:
                    mapq[mq] += 1
        except BaseException:
            proc.kill()
            raise
        rc = proc.wait()
        event(argv=args, returncode=rc)
        if rc or lengths:
            raise ValueError(f"samtools exit {rc}, missing {len(lengths)} primary reads")
    n_mapped = sum(mapped_bins)
    checked = call([tool("samtools"), "view", "-c", "-F", "0x904", bam], capture_output=True, text=True)
    if n_mapped != int(checked.stdout):
        raise ValueError("Mapped count disagrees with samtools")
    all_fractions = [v for values in fractions for v in values]
    row = dict(run_id=run_id, n_input=n_input, n_mapped=n_mapped, mapping_rate=n_mapped/n_input,
               aligned_fraction_mean=statistics.mean(all_fractions), aligned_fraction_median=statistics.median(all_fractions),
               pct_aligned_ge_90=100*sum(v >= .9 for v in all_fractions)/n_input,
               primary_spliced=sum(counts[g, "spliced"] for g in ("human","sirv","other")),
               all_junction_observations=sum(counts[g, "total"] for g in ("human","sirv","other")),
               unknown_strand_junctions=counts["unknown_strand"])
    for subset, prefix in (("human",""), ("sirv","sirv_")):
        total, matched = counts[subset, "total"], counts[subset, "matched"]
        row.update({subset+"_reads": counts[subset, "reads"], subset+"_spliced_reads": counts[subset, "spliced"],
                    prefix+"junctions_matched": matched, prefix+"junctions_total": total,
                    prefix+"junction_concordance": matched/total if total else NA})
    row["sirv_annotation_source"] = str(P["sirv_annotation"] if P["sirv_annotation"].is_file() else P["annotation"])
    if not include_sirv:
        row.update({key: NA for key in row if key.startswith("sirv_")})
    bins = [dict(run_id=run_id, length_bin=b, n_input=len(v), n_mapped=m,
                 mapping_rate=m/len(v) if v else NA, aligned_fraction_median=statistics.median(v) if v else NA)
            for b,v,m in zip(BINS, fractions, mapped_bins)]
    return dict(summary=row, bins=bins, mapq=dict(mapq))
