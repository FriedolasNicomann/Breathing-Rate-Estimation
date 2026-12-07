"""
run_first_pass.py - Run the PCG breathing-rate pipeline on all recordings.

Usage:
    python src/run_first_pass.py data/raw out

Expects files named  <Participant>_<condition>[_<reference breaths/min>].wav
(e.g. Adam_still_14.wav). The reference value is the breath count from the video.
Writes results.csv, one diagnostic figure per recording and an agreement plot.
"""

import csv
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pcg_resp import FS_RESP, FS_WORK, SQI_MIN, analyse

METHODS = ["AM", "FM", "BW", "LF"]
NAME_RE = re.compile(r"^(?P<pid>[A-Za-z0-9]+)_(?P<cond>[A-Za-z]+)(?:_(?P<ref>\d+(?:\.\d+)?))?_*$")


def parse_name(path):
    stem = os.path.splitext(os.path.basename(path))[0]
    m = NAME_RE.match(stem)
    if not m:
        return stem, None, None
    ref = float(m["ref"]) if m["ref"] else np.nan
    return m["pid"].capitalize(), m["cond"].lower(), ref


def diagnostic_figure(res, ref, out_png):
    d = res.debug
    t = np.arange(len(d["hs"])) / FS_WORK
    fig, ax = plt.subplots(4, 1, figsize=(11, 9))
    ax[0].plot(t, d["hs"], lw=0.3, color="0.3")
    ax[0].set_xlim(0, min(15, t[-1]))
    ax[0].set_title(f"{res.name}  |  heart-sound band 20-150 Hz (first 15 s)", fontsize=10)
    ax[1].plot(t, d["env"], lw=0.5, color="0.3")
    ax[1].plot(d["pk"] / FS_WORK, d["env"][d["pk"]], "o", ms=3, color="#c0392b")
    ax[1].set_xlim(0, min(15, t[-1]))
    ax[1].set_title(f"Shannon envelope + detected beats  (HR ~ {res.hr_bpm:.0f} bpm)", fontsize=10)
    for k in METHODS:
        y = d["surrogates"][k]
        if y.size:
            ax[2].plot(np.arange(len(y)) / FS_RESP, y / (np.std(y) + 1e-12), lw=0.9, label=k)
    ax[2].set_title("Respiratory surrogate signals (z-scored, 0.08-0.75 Hz)", fontsize=10)
    ax[2].legend(ncol=4, fontsize=8)
    for k in METHODS:
        f, P = d["spectra"][k]
        if f is not None:
            ax[3].plot(60 * f, P / P.max(), lw=1,
                       label=f"{k}: {res.rates[k]:.1f}/min (SQI {res.sqi[k]:.2f})")
    if np.isfinite(ref):
        ax[3].axvline(ref, color="k", ls="--", lw=1, label=f"video ref {ref:g}/min")
    ax[3].set_xlabel("breaths / min")
    ax[3].set_title("Normalised spectra of surrogates", fontsize=10)
    ax[3].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=90)
    plt.close(fig)


def main(data_dir, out_dir):
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    rows = []
    for path in sorted(glob.glob(os.path.join(data_dir, "**", "*.wav"), recursive=True)):
        pid, cond, ref = parse_name(path)
        res = analyse(path, name=os.path.basename(path))
        diagnostic_figure(res, ref, os.path.join(out_dir, "figures",
                                                 os.path.basename(path).replace(".wav", ".png")))
        row = dict(file=os.path.basename(path), participant=pid, condition=cond, ref_bpm=ref,
                   duration_s=round(res.duration_s, 1), trimmed_start_s=round(res.start_offset_s, 1),
                   clip_pct=round(100 * res.clip_frac, 2), hr_bpm=round(res.hr_bpm, 1),
                   n_beats=res.n_beats, bad_intervals=res.n_bad_intervals,
                   amp_outliers=res.n_amp_outliers)
        for k in METHODS:
            row[f"{k}_bpm"] = round(res.rates[k], 1)
            row[f"{k}_sqi"] = round(res.sqi[k], 2)
        row["fused_bpm"] = round(res.fused, 1)
        rows.append(row)
        print(f"{row['file']:28s} ref={ref:>4} " +
              " ".join(f"{k}={row[k+'_bpm']:>5}({row[k+'_sqi']:.2f})" for k in METHODS) +
              f"  fused={row['fused_bpm']}  HR={row['hr_bpm']}  clip={row['clip_pct']}%")

    with open(os.path.join(out_dir, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # ---------- agreement with video reference (labelled recordings only)
    lab = [r for r in rows if np.isfinite(r["ref_bpm"])]
    print(f"\nAgreement with video reference (n = {len(lab)} labelled recordings)")
    summary = {}
    for k in METHODS + ["fused"]:
        e = np.array([r[f"{k}_bpm"] - r["ref_bpm"] for r in lab], float)
        e = e[np.isfinite(e)]
        within2 = np.mean(np.abs(e) <= 2) * 100 if e.size else np.nan
        summary[k] = (np.mean(np.abs(e)), np.mean(e), np.std(e, ddof=1), within2, e.size)
        print(f"  {k:6s} MAE={summary[k][0]:5.1f}  bias={summary[k][1]:+5.1f}  "
              f"SD={summary[k][2]:4.1f}  within+-2={within2:5.1f}%  n={e.size}")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    mk = {"still": "o", "stand": "D", "metronome": "s", "exercise": "^"}
    col = {"still": "#1f77b4", "stand": "#9467bd", "metronome": "#2ca02c", "exercise": "#d62728"}
    for r in lab:
        ax[0].scatter(r["ref_bpm"], r["fused_bpm"], marker=mk.get(r["condition"], "x"),
                      color=col.get(r["condition"], "0.4"), s=55, label=r["condition"])
        ax[0].annotate(r["participant"][:2], (r["ref_bpm"], r["fused_bpm"]),
                       xytext=(4, -10), textcoords="offset points", fontsize=7)
    lim = [0, 45]
    ax[0].plot(lim, lim, "k--", lw=0.8)
    ax[0].set(xlim=lim, ylim=lim, xlabel="video reference (breaths/min)",
              ylabel="PCG estimate, fused (breaths/min)", title="Estimate vs reference")
    h, l = ax[0].get_legend_handles_labels()
    ax[0].legend(dict(zip(l, h)).values(), dict(zip(l, h)).keys())
    m = np.array([(r["ref_bpm"] + r["fused_bpm"]) / 2 for r in lab])
    d = np.array([r["fused_bpm"] - r["ref_bpm"] for r in lab])
    ok = np.isfinite(d)
    for r, mi, di in zip(lab, m, d):
        if np.isfinite(di):
            ax[1].scatter(mi, di, marker=mk.get(r["condition"], "x"),
                          color=col.get(r["condition"], "0.4"), s=55)
    b, s = d[ok].mean(), d[ok].std(ddof=1)
    for y, ls in [(b, "-"), (b + 1.96 * s, "--"), (b - 1.96 * s, "--")]:
        ax[1].axhline(y, color="k", ls=ls, lw=0.8)
    ax[1].set(xlabel="mean of methods", ylabel="PCG - video (breaths/min)",
              title=f"Bland-Altman (bias {b:+.1f}, LoA +-{1.96*s:.1f})")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "agreement.png"), dpi=90)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
