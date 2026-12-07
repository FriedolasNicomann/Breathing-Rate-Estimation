"""
analysis.py - Agreement between the PCG estimates and the video reference.

Usage:
    python src/analysis.py results/v2 data/raw

Reads results.csv from run_pipeline.py and writes to the same folder:
    summary_methods.csv      error per estimator and surrogate, dev and test set
    summary_conditions.csv   error of the main estimate per condition
    summary_variants.csv     envelope / harmonic check variants (ablation)
    ar_order.csv             AR order sweep on the development set
    fig_agreement.png        estimate vs video and Bland-Altman plot (main estimate)
    fig_methods.png          MAE per surrogate and estimator (test set)
    fig_conditions.png       absolute error per condition
    fig_ar_order.png         AR order sweep (development set)
    fig_clipping.png         absolute error vs amount of clipping

Statistics: mean absolute error, bias and 95% limits of agreement (Bland and Altman,
1986), share of recordings within +-2 breaths/min, Pearson correlation.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import pcg_resp as pr

MAIN = dict(envelope="hilbert", harmonic_check=1, estimator="welch", method="best")
COND = {"still": "standing", "stand": "standing", "metronome": "metronome", "exercise": "exercise"}
COLORS = {"standing": "#257de0", "metronome": "#f47230", "exercise": "#00b894"}
MARKERS = {"standing": "o", "metronome": "s", "exercise": "^"}
TEXT = "#191919"
GRID = "#d9d9d9"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": TEXT,
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.5, "axes.spines.top": False,
                     "axes.spines.right": False})


def agreement(est, ref):
    e = np.asarray(est, float) - np.asarray(ref, float)
    ok = np.isfinite(e)
    e, est, ref = e[ok], np.asarray(est, float)[ok], np.asarray(ref, float)[ok]
    if e.size < 3:
        return dict(n=e.size)
    sd = e.std(ddof=1)
    return dict(n=e.size, mae=np.abs(e).mean(), rmse=np.sqrt((e ** 2).mean()), bias=e.mean(),
                loa_low=e.mean() - 1.96 * sd, loa_high=e.mean() + 1.96 * sd,
                within2=np.mean(np.abs(e) <= 2),
                r=np.corrcoef(est, ref)[0, 1] if ref.std() > 0 else np.nan)


def select(df, **kw):
    m = np.ones(len(df), bool)
    for k, v in kw.items():
        m &= df[k].values == v
    return df[m]


def table(df, groups, **fixed):
    rows = []
    for keys, g in df.groupby(groups):
        g = select(g, **fixed)
        if len(g):
            rows.append(dict(zip(groups, keys if isinstance(keys, tuple) else (keys,)),
                             **agreement(g.rate_bpm, g.ref_bpm)))
    return pd.DataFrame(rows).round(3)


def fig_agreement(d, out):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for c in COLORS:
        g = d[d.cond == c]
        for ds, fill in [("development", "white"), ("test", COLORS[c])]:
            h = g[g.dataset == ds]
            ax[0].scatter(h.ref_bpm, h.rate_bpm, marker=MARKERS[c], s=45, facecolor=fill,
                          edgecolor=COLORS[c], linewidth=1.2, label=f"{c} ({'dev' if ds == 'development' else 'test'})")
            ax[1].scatter((h.ref_bpm + h.rate_bpm) / 2, h.rate_bpm - h.ref_bpm, marker=MARKERS[c],
                          s=45, facecolor=fill, edgecolor=COLORS[c], linewidth=1.2)
    ax[0].plot([0, 40], [0, 40], color="#666666", lw=0.8, ls="--")
    ax[0].set(xlim=(0, 40), ylim=(0, 40), xlabel="video reference (breaths/min)",
              ylabel="PCG estimate (breaths/min)", title="Estimate vs video")
    ax[0].legend(fontsize=7, frameon=False)
    a = agreement(d.rate_bpm, d.ref_bpm)
    for y, ls in [(a["bias"], "-"), (a["loa_low"], "--"), (a["loa_high"], "--")]:
        ax[1].axhline(y, color="#666666", ls=ls, lw=0.8)
    ax[1].text(1, a["loa_high"], f"+1.96 SD = {a['loa_high']:.1f}", ha="left", va="bottom", fontsize=7)
    ax[1].text(1, a["loa_low"], f"-1.96 SD = {a['loa_low']:.1f}", ha="left", va="top", fontsize=7)
    ax[1].text(1, a["bias"], f"bias = {a['bias']:+.1f}", ha="left", va="bottom", fontsize=7)
    ax[1].set(xlim=(0, 40), xlabel="mean of PCG and video (breaths/min)",
              ylabel="PCG - video (breaths/min)", title=f"Bland-Altman (n = {a['n']})")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def fig_methods(sm, out):
    t = sm[sm.dataset == "test"]
    methods = ["AM", "FM", "BW", "LF", "PCA", "median", "best"]
    ests = [("welch", "Welch", "#257de0"), ("ar", "AR (order 20)", "#f47230"), ("count", "peak count", "#00b894")]
    fig, ax = plt.subplots(figsize=(9, 3.6))
    w = 0.26
    for i, (e, lab, col) in enumerate(ests):
        vals = [t[(t.estimator == e) & (t.method == m)].mae.squeeze() if len(t[(t.estimator == e) & (t.method == m)]) else np.nan
                for m in methods]
        ax.bar(np.arange(len(methods)) + (i - 1) * w, vals, w * 0.92, color=col, label=lab)
    ax.set_xticks(range(len(methods)), ["AM", "FM", "BW", "LF", "PCA", "median\nfusion", "highest SQI\nfusion"])
    ax.set_ylabel("MAE (breaths/min)")
    ax.set_title("Error per surrogate and estimator, test set (n = 18)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def fig_conditions(d, out):
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for i, c in enumerate(COLORS):
        e = np.abs(d[d.cond == c].rate_bpm - d[d.cond == c].ref_bpm).values
        x = i + np.linspace(-0.12, 0.12, len(e))
        ax.scatter(x, e, marker=MARKERS[c], s=40, color=COLORS[c])
        ax.hlines(np.median(e), i - 0.25, i + 0.25, color=TEXT, lw=1.2)
    ax.set_xticks(range(3), [f"{c}\n(n = {(d.cond == c).sum()})" for c in COLORS])
    ax.set_ylabel("|PCG - video| (breaths/min)")
    ax.set_title("Absolute error per condition (line = median)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def ar_order_sweep(df, data_dir, orders=(4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 40)):
    dev = df[(df.dataset == "development") & np.isfinite(df.ref_bpm)][["file", "ref_bpm"]].drop_duplicates()
    surr = {f: pr.analyse(os.path.join(data_dir, f)).debug["surrogates"] for f in dev.file}
    rows = []
    for p in orders:
        err = {m: [] for m in pr.METHODS + ["best"]}
        for f, ref in zip(dev.file, dev.ref_bpm):
            best = (-1, np.nan)
            for m in pr.METHODS:
                if surr[f][m].size == 0:
                    continue
                fr, P = pr.ar_spectrum(surr[f][m], pr.FS_RESP, order=p)
                r, q, *_ = pr.band_peak(fr, P)
                err[m].append(abs(r - ref))
                best = max(best, (q, r))
            err["best"].append(abs(best[1] - ref))
        rows.append(dict(order=p, **{m: np.mean(v) for m, v in err.items()}))
    return pd.DataFrame(rows).round(3)


def fig_ar_order(ar, out):
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for m, col in [("AM", "#257de0"), ("BW", "#f47230"), ("best", "#00b894")]:
        ax.plot(ar.order, ar[m], color=col, lw=2, marker="o", ms=4, label=m if m != "best" else "highest SQI")
    ax.axvline(pr.AR_ORDER, color="#666666", ls="--", lw=0.8)
    ax.set(xlabel="AR model order", ylabel="MAE (breaths/min)", title="AR order, development set (n = 9)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def fig_clipping(d, out):
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    for c in COLORS:
        g = d[d.cond == c]
        ax.scatter(g.clip_pct, np.abs(g.rate_bpm - g.ref_bpm), marker=MARKERS[c], s=40, color=COLORS[c], label=c)
    ax.set(xlabel="clipped samples (%)", ylabel="|PCG - video| (breaths/min)", title="Error vs clipping")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main(res_dir, data_dir):
    df = pd.read_csv(os.path.join(res_dir, "results.csv"), dtype={"subject": str})
    df["cond"] = df.condition.map(COND)
    lab = df[np.isfinite(df.ref_bpm)]

    sm = table(lab, ["dataset", "estimator", "method"], envelope="hilbert", harmonic_check=1)
    sm.to_csv(os.path.join(res_dir, "summary_methods.csv"), index=False)
    main_df = select(lab, **MAIN)
    sc = pd.concat([table(main_df, ["cond"]), table(main_df, ["dataset", "cond"])])
    sc.to_csv(os.path.join(res_dir, "summary_conditions.csv"), index=False)
    sv = table(lab, ["envelope", "harmonic_check", "dataset", "method"], estimator="welch")
    sv = sv[sv.method.isin(["median", "best", "PCA"])]
    sv.to_csv(os.path.join(res_dir, "summary_variants.csv"), index=False)

    fig_agreement(main_df, os.path.join(res_dir, "fig_agreement.png"))
    fig_methods(sm, os.path.join(res_dir, "fig_methods.png"))
    fig_conditions(main_df, os.path.join(res_dir, "fig_conditions.png"))
    fig_clipping(main_df, os.path.join(res_dir, "fig_clipping.png"))
    ar = ar_order_sweep(df, data_dir)
    ar.to_csv(os.path.join(res_dir, "ar_order.csv"), index=False)
    fig_ar_order(ar, os.path.join(res_dir, "fig_ar_order.png"))

    pd.set_option("display.width", 160)
    print("Main estimate (Hilbert envelope, Welch, highest SQI surrogate, harmonic check)")
    print(table(main_df, ["dataset"]).to_string(index=False))
    print(sc.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
