"""Summarize the two prespecified paired sweeps and render figures."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from common import C, CONFIG_PATH, NA, OUT, sha, write_rows
from jobs import commit_stage, parameters

M = OUT / "metrics"
REQUIRED = ("n_input n_mapped mapping_rate aligned_fraction_mean aligned_fraction_median junctions_matched "
            "junctions_total junction_concordance sirv_reads sirv_junctions_matched sirv_junctions_total "
            "median_runtime_s runtime_iqr_s peak_ram_bytes index_build_s").split()


def publish(results, timings, indexes, len_input):
    M.mkdir(parents=True, exist_ok=True)
    rows, bins, mapq, replicates = [], [], [], []
    for name in C["run_ids"]:
        k,m = parameters(name)
        row = dict(run_id=name, k=k, m=m, w=C["w"], **dict.fromkeys(REQUIRED, NA))
        row["n_input"] = len_input
        row["status"] = "awaiting_alignment"
        if name in results:
            data = results[name]
            row.update(data["summary"], status="awaiting_timing")
            bins.extend(data["bins"])
            mapq.extend(dict(run_id=name, MAPQ=q, n_reads=n) for q,n in data["mapq"].items())
        if k in indexes:
            r = indexes[k][1]["results"]
            row.update(index_build_s=r["wall_s"], index_peak_ram_bytes=r["peak_ram_bytes"])
        trials = timings.get(name, [])
        replicates.extend(trials)
        if len(trials) == C["timing_repetitions"]:
            secs = [r["wall_s"] for r in trials]
            q1, med, q3 = np.percentile(secs, [25,50,75])
            mem = [r["peak_ram_bytes"] for r in trials]
            rate = [r["reads_per_s"] for r in trials]
            row.update(status="complete", median_runtime_s=med, runtime_iqr_s=q3-q1,
                       runtime_q1_s=q1, runtime_q3_s=q3, peak_ram_bytes=np.median(mem),
                       peak_ram_iqr_bytes=np.subtract(*np.percentile(mem,[75,25])),
                       median_reads_per_s=np.median(rate), reads_per_s_iqr=np.subtract(*np.percentile(rate,[75,25])))
        rows.append(row)
    frame = pd.DataFrame(rows)
    base = frame.loc[frame.run_id == C["baseline"], "median_runtime_s"].iloc[0]
    if base != NA:
        frame["speedup_vs_baseline"] = base / pd.to_numeric(frame.median_runtime_s, errors="coerce")
    frame.to_csv(M/"benchmark_summary.csv",index=False,na_rep=NA)
    for file, data in [("length_bins",bins), ("mapped_mapq",mapq), ("timing_repetitions",replicates)]:
        if data:
            write_rows(M/(file+".csv"),data)


def load_reads(name):
    df = pd.read_csv(M/f"read_level.{name}.csv.gz", usecols=["read_id","run_id","read_length","mapped",
                     "aligned_fraction","junctions","matched","group"], dtype={"read_id":str}, keep_default_na=False)
    if not df.run_id.eq(name).all():
        raise ValueError(f"Wrong run labels in {name}")
    return df.set_index("read_id",verify_integrity=True)


def paired_mean_ci(delta, rng):
    # Multinomial category counts exactly reproduce the nonparametric ID bootstrap
    # for the mean without materializing 262,032 sampled IDs per iteration.
    values, counts = np.unique(delta, return_counts=True)
    probs = counts / counts.sum()
    boots = []
    for lo in range(0, C["bootstrap_repetitions"], 16):
        n = min(16, C["bootstrap_repetitions"]-lo)
        draws = rng.multinomial(len(delta), probs, size=n)
        boots.extend((draws @ values)/len(delta))
    return np.percentile(boots,[2.5,97.5])


def sirv_effect(base, run, rng):
    def counts(df):
        active = df.group.eq("sirv") & df.junctions.gt(0)
        return df[["matched","junctions"]].where(active, 0, axis=0).to_numpy()
    a, b = counts(base), counts(run)
    n_a, n_b = (v[:,1] > 0 for v in (a,b))
    keep = n_a | n_b
    an, ad = a.sum(axis=0)
    bn, bd = b.sum(axis=0)
    effect = 100*(bn/bd-an/ad) if ad and bd else np.nan
    result = dict(effect=effect, ci_low=np.nan, ci_high=np.nan, baseline_matches=an,
                  baseline_observations=ad, run_matches=bn, run_observations=bd,
                  baseline_spliced_reads=n_a.sum(), run_spliced_reads=n_b.sum())
    if min(n_a.sum(),n_b.sum()) < C["min_spliced_sirv_reads_for_ci"]:
        return dict(result,ci_status="insufficient SIRV-spliced reads")
    pairs, freq = np.unique(np.column_stack((a[keep],b[keep])), axis=0, return_counts=True)
    boots = []
    for _ in range(C["bootstrap_repetitions"]):
        an,ad,bn,bd = rng.multinomial(freq.sum(),freq/freq.sum()) @ pairs
        if ad and bd:
            boots.append(100*(bn/bd-an/ad))
    result["ci_low"], result["ci_high"] = np.percentile(boots,[2.5,97.5])
    return dict(result,ci_status="paired bootstrap of contributing read clusters")


def comparisons(include_sirv=True):
    rng = np.random.default_rng(C["seed"])
    base = load_reads(C["baseline"])
    rows = []
    for name in C["run_ids"]:
        if name == C["baseline"]:
            continue
        run = load_reads(name)
        if len(run) != len(base) or not base.index.isin(run.index).all():
            raise ValueError(f"Input read IDs changed in {name}")
        run = run.loc[base.index]
        if not base.read_length.equals(run.read_length):
            raise ValueError(f"Read lengths changed in {name}")
        shared = dict(run_id=name, baseline=C["baseline"], sweep="m" if parameters(name)[0]==15 else "k",
                      n_paired_reads=len(run))
        for col, label in (("mapped","mapping_rate_pp"), ("aligned_fraction","mean_aligned_fraction_pp")):
            delta = run[col].to_numpy(dtype=float) - base[col].to_numpy(dtype=float)
            lo, hi = paired_mean_ci(delta*100, rng)
            row = dict(shared, metric=label, effect=100*delta.mean(), ci_low=lo, ci_high=hi)
            if col == "mapped":
                gained, lost = int((delta>0).sum()), int((delta<0).sum())
                row.update(gained=gained,lost=lost,p_value=binomtest(gained,gained+lost).pvalue if gained+lost else 1.)
            rows.append(row)
        if include_sirv:
            rows.append(dict(shared,metric="sirv_junction_concordance_pp",**sirv_effect(base,run,rng)))
    stats = pd.DataFrame(rows)
    # Family-wise error across all eight prespecified mapping contrasts.
    p = stats.p_value.dropna().sort_values()
    stats.loc[p.index,"p_holm"] = np.minimum(1,np.maximum.accumulate(p*np.arange(len(p),0,-1)))
    return stats


def plot_results(frame, stats, figdir, efficiency_csv):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    baseline = C["baseline"]
    include_sirv = frame.sirv_junctions_total.notna().any()
    def save(fig, name):
        for suffix in ("png","pdf"):
            fig.savefig(figdir/(name+"."+suffix), dpi=300, bbox_inches="tight")
        plt.close(fig)
    for par,mask in [("k",frame.m==40),("m",frame.k==15)]:
        d = frame[mask].sort_values(par)
        x = np.arange(len(d))
        fig, axes = plt.subplots(2,2,figsize=(10,7),layout="constrained")
        ax, effect_ax, quality_ax, counts_ax = axes.flat
        ax.plot(x,100*d.mapping_rate,"o-",color="#245482")
        ax.set_ylabel("Primary mapped reads (%)")
        effects = stats[stats.metric=="mapping_rate_pp"].set_index("run_id").reindex(d.run_id)
        effects.loc[baseline,["effect","ci_low","ci_high"]] = 0.
        effect_ax.vlines(x,effects.ci_low,effects.ci_high,color="#245482")
        effect_ax.plot(x,effects.effect,"o",color="#245482")
        effect_ax.axhline(0,color="grey",lw=.7)
        effect_ax.set_ylabel("Mapping change vs baseline (pp)\n95% paired bootstrap CI")
        if par=="k":
            for col,label in [("junction_concordance","Human"),("sirv_junction_concordance","SIRV")]:
                if label == "Human" or include_sirv:
                    quality_ax.plot(x,100*d[col],"o-",label=label)
            quality_ax.set_ylabel("Annotated junction observations (%)")
            quality_ax.legend()
        else:
            quality_ax.plot(x,100*d.aligned_fraction_mean,"o-",color="#895226")
            quality_ax.set_ylabel("Mean aligned query fraction (%)")
        counts_ax.axis("off")
        cells = [[str(v), f"{int(h):,}"] for v,h in zip(d[par],d.junctions_total)]
        labels = [par, "Human N"]
        if include_sirv:
            labels.extend(["SIRV N","SIRV reads"])
            for cell,s,n in zip(cells,d.sirv_junctions_total,d.sirv_spliced_reads):
                cell.extend([f"{int(s):,}",f"{int(n):,}"])
        else:
            labels.append("Spliced chr1 reads")
            for cell,n in zip(cells,d.human_spliced_reads):
                cell.append(f"{int(n):,}")
        counts_ax.table(cellText=cells,colLabels=labels,loc="center")
        counts_ax.set_title("Called junctions (N) and contributing reads")
        for a in (ax,effect_ax,quality_ax):
            a.axvline(list(d.run_id).index(baseline),color="#555555",ls=":",label="Baseline")
            a.set_xticks(x,d[par])
            a.set_xlabel("Minimizer length (k)" if par=="k" else "Minimum chaining score (m)")
            a.spines[["right","top"]].set_visible(False)
        fig.suptitle("Minimizer length at m = 40" if par=="k" else "Minimum chaining score at k = 15")
        save(fig, "figure1_k" if par=="k" else "figure2_m")
    # Define the frontier on these two measured dimensions only.
    sirv_ok = frame.sirv_spliced_reads.min() >= C["min_spliced_sirv_reads_for_ci"]
    measure = "sirv_junction_concordance" if sirv_ok else "junction_concordance"
    label = "SIRV" if sirv_ok else "Human"
    points = frame.copy()
    points["pareto_metric"] = measure
    points["pareto"] = [not ((frame.median_runtime_s <= r.median_runtime_s) & (frame[measure] >= r[measure])
                        & ((frame.median_runtime_s < r.median_runtime_s) | (frame[measure] > r[measure]))).any()
                        if pd.notna(r[measure]) else None for _,r in frame.iterrows()]
    points.to_csv(efficiency_csv,index=False,na_rep=NA)
    fig = efficiency_figure(points, measure, label, baseline)
    for suffix in ("png", "pdf"):
        fig.savefig(figdir / f"figure3_efficiency.{suffix}", dpi=300)
    plt.close(fig)


def efficiency_figure(points, measure, reference_label, baseline):
    import matplotlib.pyplot as plt

    fig, (concordance, mapping) = plt.subplots(1, 2, figsize=(10, 4.8), sharex=True)
    fig.subplots_adjust(left=0.073, right=0.985, bottom=0.34, top=0.94, wspace=0.24)
    front = points[points.pareto.eq(True)].sort_values("median_runtime_s")
    if len(front) > 1:
        concordance.plot(front.median_runtime_s, 100 * front[measure], "--", color="grey",
                         label="Pareto frontier", zorder=1)
        concordance.legend()

    handles = []
    for number, row in enumerate(points.itertuples(index=False), 1):
        if row.run_id == baseline:
            marker, color = "*", "#222222"
        elif row.k == 15:
            marker, color = "s", "#ac571e"
        else:
            marker, color = "o", "#066f79"

        for ax, fraction in ((concordance, getattr(row, measure)), (mapping, row.mapping_rate)):
            x, y = row.median_runtime_s, 100 * fraction
            point = ax.scatter(x, y, marker=marker, color=color, s=70 if marker == "*" else 45)
            if pd.notna(y):
                dx, dy = (-12, -10) if row.run_id == baseline else (4, 3)
                ax.annotate(str(number), (x, y), xytext=(dx, dy), textcoords="offset points",
                            fontsize=9)
            if ax is mapping:
                label = f"{number}  {row.run_id}"
                point.set_label(label + (" (baseline)" if row.run_id == baseline else ""))
                handles.append(point)

    for ax in (concordance, mapping):
        ax.set_xlabel("Median mapping time (s, prebuilt index)")
        ax.margins(x=0.075, y=0.105)
    concordance.set_ylabel(f"{reference_label} annotated junction observations (%)")
    mapping.set_ylabel("Primary mapped reads (%)")
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.01),
               ncols=3, frameon=False, handletextpad=0.4, columnspacing=2.2)
    return fig


def analyze(force=False):
    summary = pd.read_csv(M/"benchmark_summary.csv")
    if set(summary.run_id) != set(C["run_ids"]) or not summary.status.eq("complete").all():
        raise ValueError("Final analysis requires all nine validated conditions and five timings each")
    figures = [OUT/"figures"/(stem+"."+ext) for stem in ("figure1_k","figure2_m","figure3_efficiency")
               for ext in ("png","pdf")]
    files = [M/"statistical_comparisons.csv", M/"efficiency.csv", *figures]
    identity = [sha(Path(__file__)), sha(CONFIG_PATH), sha(M/"benchmark_summary.csv"),
                *[sha(M/f"read_level.{name}.csv.gz") for name in C["run_ids"]]]
    def build(stats_csv, efficiency_csv, *images):
        stats = comparisons(include_sirv=summary.sirv_junctions_total.notna().any())
        stats.to_csv(stats_csv,index=False,na_rep=NA)
        plot_results(summary, stats, images[0].parent, efficiency_csv)
    commit_stage("analysis", identity, files, build, force)
