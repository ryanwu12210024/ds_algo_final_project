# WTC11 minimap2 splice-alignment benchmark

This repository runs two independent one-parameter sweeps on one ENCODE WTC11 PacBio cDNA replicate. The shared baseline is k15_m40. The run IDs, sampling seed, resource settings and paths are in [config.yaml](config.yaml). The file uses JSON syntax, a subset of YAML. The student authors the course report.

## Current execution status

The original FASTQ and the selected sample have been checksummed. The existing unfiltered sample had 262,031 reads. SeqKit sampled the original FASTQ with seed 42 into a new compressed file containing **262,032 unique read IDs and 755,567,167 bases**. The 10,000-read pilot FASTQ has also been prepared. The matched reference files are present. [Sample manifest](logs/sample.json) · [Input length bins](metrics/input_length_bins.csv) · [Preflight manifest](logs/provenance.json)

## Run the chr1 experiment in checkpoints

Use this procedure for the **chr1-only reference and the fixed 262,032 unfiltered WTC11 reads**. It retains the nine planned k/m configurations and five timing trials per configuration. This is a revision to the full GRCh38 + SIRV design in AGENTS.md. Label all mapping rates and GENCODE junction results as chr1-only. SIRV outcomes are NA. A read from an omitted chromosome can still have a partial or homologous match on chr1.

**Feasibility decision.** The chr1 index and a 10,000-read baseline completed. Pilot 2 processed one batch of 191,637 of 2,620,316 reads and stopped after 13 min 49 s on sustained warning pressure. There were no critical readings or observed swap growth. Its 4.66 GiB figure is the highest sampled *combined* mapper and sorter RSS. It is not the true process peak or a mapping rate. The 262,032-read sample is larger than the single completed batch. Its baseline must finish before treating the nine-run experiment as practical. A smaller FASTQ mainly reduces total work; the same query batch setting can still produce similar peak memory. [Pilot 2 measurements](pilot_2/metrics/performance.json) · [Validated 10,000-read run](pilot_chr1_full/metrics/default_pilot.json)

For scheduling only, scaling Pilot 2's first batch time (749.6 s) and the small pilot's 53.8 s pipeline time gives roughly **17–24 minutes for one 262,032-read baseline**. A rough baseline-speed budget for nine production runs plus 45 timing trials is **15–22 hours**. These are extrapolations from different measurements; alternate k/m values, disk I/O and background activity can change them substantially. Rebudget after a measured baseline and timing block. Nine BAMs at the small pilot's bytes per read would occupy roughly 1.8 GiB, plus four reference indexes of k-dependent size, sorting scratch, logs and metrics. Check actual disk use after each index.

### 1. Open a Terminal and define the command

Run these lines in each new Terminal window. The verified local environment already has the command-line tools and analysis packages.

```bash
cd "$HOME/Downloads/mscb/ds&algo/final-project"
chr1() { "$HOME/miniconda3/bin/python" scripts/chr1_steps.py "$@"; }
chr1 status
chr1 order
```

`status` prints one line per configuration with recorded map, metrics and timing checkpoints. `order` prints the five seeded, shuffled timing orders. Both are read-only. All new experiment artifacts go in `chr1_10pct/`. To use another volume, export `CHR1_WORK` to a dedicated directory before calling `chr1` and repeat that export in future sessions. Use one active job per workspace.

### 2. Verify the inputs and reuse the baseline index

```bash
chr1 check
chr1 index 15
```

`check` verifies the known compressed sample SHA-256, 262,032 unique IDs, chr1 sequence digest, GTF contigs, software versions and current resources. It writes `chr1_10pct/logs/provenance.json`. `index 15` checks the reference hash, minimap2 version, k/w settings and file checksum against the successful pilot's index receipt; the shared index stays in `pilot_chr1_full/indices/chr1_k15_w5.mmi`. Its original measured build cost appears in the final summary. If files fail verification, read the diagnostic before proceeding.

### 3. Run just the 262,032-read baseline, then evaluate feasibility

```bash
chr1 map k15_m40
chr1 metrics k15_m40
chr1 status
```

Run each line after the preceding line succeeds. The first writes the coordinate-sorted `chr1_10pct/bam/k15_m40.bam`, its `.bai`, samtools flagstat/idxstats, raw minimap2/sort stderr, process time/RSS and a map receipt. It streams `minimap2 -ax splice:hq -ub -m 40 -t 4 INDEX READS` to `samtools sort -@ 2 -m 256M`. The second writes `metrics/read_level.k15_m40.csv.gz`, prints the biological summary, and records length strata and MAPQ counts in `logs/receipts/metrics_k15_m40.json`. It verifies one primary record for every FASTQ ID and cross-checks mapped counts with samtools. All relative output paths below are under `chr1_10pct/`.

For a compact checkpoint report, paste the entire block in the same Terminal:

```bash
"$HOME/miniconda3/bin/python" - <<'PY'
import json, os
from pathlib import Path
work = Path(os.getenv("CHR1_WORK", "chr1_10pct"))
def results(stage):
    return json.loads((work / "logs/receipts" / (stage + ".json")).read_text())["results"]
m = results("map_k15_m40")
s = results("metrics_k15_m40")["summary"]
print(f"Input {s['n_input']:,}; mapped to chr1 {s['n_mapped']:,} ({s['mapping_rate']:.2%})")
print(f"Map + sort {m['pipeline_wall_s']/60:.1f} min; mapper peak {m['mapper']['peak_rss_bytes']/2**30:.2f} GiB")
print(f"BAM {m['bam_bytes']/2**20:.1f} MiB; annotated/called junctions {s['junctions_matched']:,}/{s['junctions_total']:,}")
PY
df -h "${CHR1_WORK:-chr1_10pct}"
```

**Proceed** if both stages finish, the input count is exactly 262,032, and the measured baseline duration and available storage fit your budget. Mapping rate is an outcome, so there is no minimum pass percentage. **Stop here** if resource monitoring kills the job or validation fails. Read the final error and `logs/commands.jsonl`; keep failed runs separate from measured outcomes. If the problem is transient, rerun that one command. A repeated pressure stop means feasibility at these settings is still unproven. The successfully validated 10,000-read cohort is a possible separately labeled design if you decide to change scope.

### 4. Run the five additional m conditions

Use the verified k15 index for each. The baseline already counts for this sweep. A single independently runnable pair is:

```bash
chr1 map k15_m20
chr1 metrics k15_m20
```

Repeat the pair with `k15_m80`, `k15_m160`, `k15_m320` and `k15_m640`. Alternatively, paste this loop; it also safely revisits the first pair if already completed:

```bash
for m in 20 80 160 320 640; do
  run="k15_m${m}"
  chr1 map "$run" && chr1 metrics "$run" || break
done
```

Each pair produces its own BAM/BAI, per-read table and receipts with the same names as step 3, using its run ID.

### 5. Run the three additional k conditions

Each new k needs its own chr1 index with w fixed at 5. The following commands illustrate a complete checkpoint:

```bash
chr1 index 13
chr1 map k13_m40
chr1 metrics k13_m40
```

Repeat for k17 and k19, or run:

```bash
for k in 17 19; do
  run="k${k}_m40"
  chr1 index "$k" && chr1 map "$run" && chr1 metrics "$run" || break
done
chr1 status
```

New indexes are `indices/chr1_k13_w5.mmi`, `indices/chr1_k17_w5.mmi` and `indices/chr1_k19_w5.mmi`. Index receipts store build seconds, peak RSS, checksums and k/w read from the MMI header. Before the timing step, all nine status lines should show `map=1 metrics=1`.

### 6. Measure mapping time in five blocks

```bash
chr1 time 1 --one
chr1 status
```

`--one` completes the next outstanding trial within that block. Repeat as often as desired. To finish block 1 and then start each remaining block when convenient:

```bash
chr1 time 1
chr1 time 2
chr1 time 3
chr1 time 4
chr1 time 5
```

Each block has nine trials. Each trial calls macOS `/usr/bin/time -lp` on minimap2 with the prebuilt index, the same input and flags, and SAM output to `/dev/null`. Each writes `logs/timings/time_<block>_<run>.json` with seconds, peak RSS in bytes and reads/s, plus raw stderr and a receipt. These times include index loading and exclude index building, BAM sorting and compression. Five timing trials are machine repetitions. A finished trial is verified and skipped on a repeated command.

### 7. Produce and inspect final results

```bash
chr1 status
chr1 analyze
ls "${CHR1_WORK:-chr1_10pct}/metrics" "${CHR1_WORK:-chr1_10pct}/figures"
```

`analyze` verifies the input identities and receipts and requires nine measured conditions and five timings per condition. It writes `metrics/benchmark_summary.csv` (nine rows), `length_bins.csv`, `mapped_mapq.csv`, `timing_repetitions.csv` (45 rows), `statistical_comparisons.csv` (eight paired contrasts each for mapping and mean aligned fraction), and `efficiency.csv`. The three figures are saved as PNG and PDF. Mapping effects are in percentage points with 2,000 paired bootstrap resamples; mapping comparisons include exact McNemar p-values and Holm adjustment. Chr1 junction concordance is annotation agreement. Use the mapping fraction and called-junction denominators alongside it.

**Pausing and resuming.** The cleanest stopping point is after any single command or trial. Ctrl-C during an index, alignment, metric extraction or timing trial abandons that active unit; rerunning the same command starts that unit from the beginning and retains previously committed units. Minimap2 cannot resume from a read offset in a failed BAM. Re-enter the step 1 function in a new Terminal, run `chr1 status`, then the next command. A map that finished before a metrics interruption can be reused. Each job starts at normal pressure. The experimental stages allow 30 seconds of continuous warning pressure, with the configured critical-pressure, swap-growth and disk checks. The driver records commands and status in `logs/commands.jsonl`; the default workspace uses no Codex session or API credits.


### Figure 4 peak memory comparisons

Run `Rscript --vanilla scripts/plot_mapping_ram.R` to regenerate the writeup's peak-RSS box plots and `chr1_10pct_grace120/metrics/peak_mapping_ram_comparisons.csv`. The script also accepts a timing CSV and a figure directory as positional arguments. It writes the comparison CSV beside the input.

Each comparison pairs a setting with `k15_m40` by timing block. The effect in the CSV is the mean of the five within-block RSS differences in GiB (setting minus baseline). The percentages above the boxes describe changes in the group medians. Under the null that the two labels are exchangeable within each block, the test enumerates all 32 ways to swap the labels and counts effects at least as large in absolute value as the observed effect. The CSV includes both the two-sided p-value and its Holm adjustment across the eight baseline comparisons. The smallest attainable two-sided p-value is 2/32. These exploratory tests describe completed runs on this machine. Some trials required retries, so the results depend on the timing and retry protocol.

## Inputs and software

Place these files under the project or set the path variables below. The local human-only genome, length-filtered FASTQ, and cookbook examples are outside the experimental design.

| Default path | Source or purpose |
|---|---|
| `data/ENCFF563QZR.fastq` | Original FASTQ. The compressed download also works via `BENCH_ORIGINAL`. [ENCODE FASTQ](https://www.encodeproject.org/files/ENCFF563QZR/@@download/ENCFF563QZR.fastq.gz) |
| `data/pacbio_10pct.fastq.gz` | Selected unfiltered sample. An existing exact-count sample, including the uncompressed candidate, is reused after count and ID checks. |
| `reference/lrgasp_grch38_sirvs.fasta.gz` | Required GRCh38 no-alt genome with spike-ins. [Download FASTA](https://cgl.gi.ucsc.edu/data/LRGASP/data/references/lrgasp_grch38_sirvs.fasta.gz) |
| `reference/lrgasp_gencode_v38_sirvs.gtf.gz` | Required matched GENCODE v38 annotation with spike-ins. [Download GTF](https://cgl.gi.ucsc.edu/data/LRGASP/data/references/lrgasp_gencode_v38_sirvs.gtf.gz) |
| `reference/lrgasp_sirvs4.gtf.gz` | Preferred dedicated SIRV annotation. If absent, use SIRV exons from the matched combined GTF and record the source. [Download SIRV GTF](https://cgl.gi.ucsc.edu/data/LRGASP/data/references/lrgasp_sirvs4.gtf.gz) |

Paths can be overridden with `BENCH_ORIGINAL`, `BENCH_SAMPLE`, `BENCH_PRIOR_SAMPLE`, `BENCH_REFERENCE`, `BENCH_ANNOTATION`, `BENCH_SIRV_ANNOTATION` and `BENCH_OUTPUT`. The last variable moves indexes, pilot files, BAMs, metrics, figures and logs together. Relative paths resolve against the project root. Set `BENCH_CONFIG` to select a different configuration file. Copying large inputs is unnecessary.

The intended platform is macOS with BSD `/usr/bin/time -lp`. The installed command-line tools are minimap2 2.31-r1302, samtools 1.25 and SeqKit 2.14.0. The analysis was checked with Python 3.13, NumPy 2.3.4, pandas 2.3.3, SciPy 1.16.2 and Matplotlib 3.10.5. To create a matching environment on another Mac:

```sh
conda create -n wtc11 --override-channels -c conda-forge -c bioconda \
  python=3.13 minimap2=2.31 samtools=1.25 seqkit=2.14.0 \
  numpy=2.3.4 pandas=2.3.3 scipy=1.16.2 matplotlib=3.10.5
conda activate wtc11
```

The launcher uses `BENCH_PYTHON` when set. Otherwise it tries an analysis-capable Python on PATH and then the local Miniconda installation. Executable lookup also supports Miniconda tools outside PATH. Preflight records resolved versions, checksums, disk availability, memory pressure and swap. [Reference manifest](https://lrgasp.github.io/lrgasp-submissions/docs/reference-genomes.html)

## Execution

From the project directory:

```sh
./scripts/benchmark --dry-run
./scripts/benchmark check
./scripts/benchmark run --pilot
./scripts/benchmark run --resume
```

The full command performs preflight, selects the verified sample, builds the k15 index, validates the pilot, then runs the full baseline and its metrics. It runs the five additional m settings against the same k15 index, followed by the k13, k17 and k19 runs with dedicated indexes. Timing, paired analysis and plotting follow. A validated pilot is reused. Use `./scripts/benchmark prepare-pilot` to verify the subset and prepare only the pilot FASTQ. `./scripts/benchmark analyze` checks and processes complete measurement tables.

For input creation, the underlying command is `seqkit sample2 -n 262032 -2 -s 42 ORIGINAL -o TEMP.fastq.gz`. SeqKit verifies counts and lengths, and the driver checks for duplicate IDs. Publication to the final sample path cannot replace an existing file. An existing compressed candidate with the wrong count requires a new `BENCH_SAMPLE` path.

The ENCODE record for replicate 1 identifies ENCLB377SXJ as unstranded. All alignments therefore use `-ub` to consider both splice orientations, with the preset splice-flank behavior and four mapper threads. No annotation is supplied to the mapper. The natural splice motif prior may reduce SIRV concordance. [Library record](https://www.encodeproject.org/libraries/ENCLB377SXJ/) · [Minimap2 manual](https://lh3.github.io/minimap2/minimap2.html)

The driver checks the k and w stored in the binary MMI header and binds the index receipt to the reference SHA-256 and minimap2 version. Each BAM passes quickcheck, indexing and primary-record validation. Receipts under `logs/receipts/` bind derived files to their dependencies and hashes. Inspect stale files or mismatches before using `--force`, which rebuilds derived artifacts. A file lock prevents simultaneous benchmark runs in one output directory.

Index builds and mappings run sequentially. The initial default budget allows 12 GiB of workspace for a new index plus a 4 GiB free-space reserve. This is a per-index starting allowance. Plan additional space for four retained indexes and nine BAMs, using the pilot index size and pilot BAM size to refine the estimate. On macOS, warning/critical pressure, loss of the disk reserve, or more than 2 GiB of swap growth during a job triggers a stop. Jobs poll every ten seconds. For a pilot that starts at normal pressure, `./scripts/benchmark run --pilot --index-warning-grace` polls every two seconds during index construction and permits 30 seconds of continuous warning pressure. Critical pressure, swap growth and disk limits are checked at each poll. The invocation and resource readings are logged. Settings are recorded in the configuration. For optional cleanup after validation, archive the entire output tree and verify its receipts, then remove individual derived BAM/BAI pairs from working storage as needed. Restore them before resuming mapping. The analysis-only command uses the metric tables.

## Measurement files

| File | Contents |
|---|---|
| `logs/provenance.json`, `logs/sample.json`, `logs/commands.jsonl` | Input/tool identities, sampling evidence, exact subprocess arguments, exit codes, and resource checks |
| `logs/timings/*.json`, `logs/*.stderr` | Wall time, peak resident bytes and raw resource output |
| `metrics/benchmark_summary.csv` | One row per unique setting. Status and NA fields distinguish unavailable measurements. Unprefixed junction fields are human. |
| `metrics/read_level.<run_id>.csv.gz` | One primary record per original input ID with length, mapping, aligned fraction, reference, MAPQ, genomic transcript strand and per-read junction counts |
| `metrics/length_bins.csv`, `metrics/mapped_mapq.csv` | Four length strata and the mapped-primary MAPQ histogram |
| `metrics/timing_repetitions.csv` | Five mapping-only trials per setting, shuffled within repetition blocks using seed 42 |
| `metrics/statistical_comparisons.csv` | Paired effects in percentage points, 95% bootstrap intervals, discordant mapping counts, exact McNemar p-values and Holm adjustment |
| `metrics/efficiency.csv`, `figures/figure*.{png,pdf}` | Source data, Pareto membership and three figures. Figures 1 and 2 also use the benchmark summary and paired comparisons. |

The denominator is the original FASTQ read count. Extraction requires exactly one primary mapped or unmapped record for each input ID, excludes SAM flags 0x100 and 0x800 and checks mapped counts against samtools. Aligned query bases are the sum of M, I, = and X operations divided by the original read length, retaining clipped bases in the denominator. Unmapped reads contribute zero.

Junction observations are CIGAR N intervals in 0-based half-open reference coordinates. Per-transcript adjacent GTF exons define exact annotated boundaries. The minimap2 ts tag is relative to the read. Reverse alignments invert it for genomic-strand matching. Missing ts allows either annotated strand and contributes to the unknown-strand junction count. Human and SIRV numerators, denominators and distinct contributing read counts are retained separately. ERCC and EBV are excluded from these two groups. A group with zero junction observations has NA concordance. These quantities measure annotation concordance. True read-origin recall and isoform accuracy require other evidence. [Minimap2 cookbook](https://github.com/lh3/minimap2/blob/master/cookbook.md)

The paired comparison joins by read ID, then bootstraps mean within-read changes 2,000 times. Sampling multinomial counts of identical differences reproduces resampling IDs for a mean. Holm adjustment covers all eight planned binary contrasts. SIRV concordance differences resample paired read clusters from the union of contributing IDs. The configured descriptive minimum for a SIRV interval is 30 spliced reads in each condition. Counts and point estimates remain available below that threshold. Figure 3 uses human concordance if any condition falls below the SIRV threshold. Its frontier maximizes the displayed concordance and minimizes median mapping time. Mapping rates and junction counts accompany the comparison.

Timing uses the same mapper arguments and prebuilt index as BAM production, sending SAM to the null device. It includes index loading and SAM generation. Sorting, indexing BAMs and building the reference index are measured separately or excluded. Runtime and throughput summaries report medians and IQRs. The summary's peak RAM is the median of five per-process peaks. Index-build seconds and peak RAM come from one build per k. Repeated timings describe machine variability. No best configuration is selected and no independent validation cohort is claimed.
