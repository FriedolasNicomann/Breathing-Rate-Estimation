"""
run_pipeline.py - Run the PCG breathing rate pipeline on all recordings.

Usage:
    python src/run_pipeline.py data/raw results/v2

Files must be named <subject>_<condition>[_<video breaths/min>].wav, e.g. 02_still_14.wav.
For every recording the main configuration (Hilbert envelope, harmonic check) is run
together with the variants used in the report (other envelopes, no harmonic check).

Output:
    results.csv     one row per recording, configuration, estimator and surrogate
    figures/        one diagnostic plot per recording (main configuration)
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

import pcg_resp as pr

NAME_RE = re.compile(r"^(?P<sid>[A-Za-z0-9]+)_(?P<cond>[A-Za-z]+)(?:_(?P<ref>\d+(?:\.\d+)?))?_*$")
MAIN = ("hilbert", True)
VARIANTS = [MAIN, ("hilbert", False), ("local_energy", True), ("local_energy", False),
            ("shannon", True), ("shannon", False)]
DEV_SUBJECTS = {"02", "07", "08", "09"}


def parse_name(path):
    stem = os.path.splitext(os.path.basename(path))[0]
    m = NAME_RE.match(stem)
    if not m:
        return stem, None, np.nan
    ref = float(m["ref"]) if m["ref"] else np.nan
    return m["sid"], m["cond"].lower(), ref


def diagnostic_figure(res, ref, out_png):
    d = res.debug
    t = np.arange(len(d["hs"])) / pr.FS_WORK
    fig, ax = plt.subplots(4, 1, figsize=(11, 9))
    ax[0].plot(t, d["hs"], lw=0.3, color="0.3")
    ax[0].set_xlim(0, min(15, t[-1]))
    ax[0].set_title(f"{res.name}: heart sound band 20-150 Hz (first 15 s)", fontsize=10)
    ax[1].plot(t, d["env"], lw=0.5, color="0.3")
    ax[1].plot(d["pk"] / pr.FS_WORK, d["env"][d["pk"]], "o", ms=3, color="#c0392b")
    ax[1].set_xlim(0, min(15, t[-1]))
    ax[1].set_title(f"Hilbert envelope and detected beats (HR about {res.hr_bpm:.0f} bpm)", fontsize=10)
    for k in pr.METHODS:
        y = d["surrogates"][k]
        if y.size:
            ax[2].plot(np.arange(len(y)) / pr.FS_RESP, y / (np.std(y) + 1e-12), lw=0.9, label=k)
    ax[2].set_title("Respiratory surrogates (z-scored, 0.08-0.75 Hz)", fontsize=10)
    ax[2].set_xlabel("time (s)")
    ax[2].legend(ncol=4, fontsize=8)
    for k in pr.METHODS:
        f, P = d["spectra"]["welch", k]
        if f is not None:
            ax[3].plot(60 * f, P / P.max(), lw=1,
                       label=f"{k}: {res.rates['welch', k]:.1f}/min (SQI {res.sqi['welch', k]:.2f})")
    if np.isfinite(ref):
        ax[3].axvline(ref, color="k", ls="--", lw=1, label=f"video {ref:g}/min")
    ax[3].set_xlabel("breaths / min")
    ax[3].set_title("Welch spectra of the surrogates (normalised)", fontsize=10)
    ax[3].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=90)
    plt.close(fig)


def main(data_dir, out_dir):
    os.makedirs(os.path.join(out_dir, "figures"), exist_ok=True)
    rows = []
    paths = sorted(glob.glob(os.path.join(data_dir, "**", "*.wav"), recursive=True))
    for path in paths:
        fname = os.path.basename(path)
        sid, cond, ref = parse_name(path)
        for env, hc in VARIANTS:
            res = pr.analyse(path, name=fname, envelope=env, harmonic_check=hc)
            if (env, hc) == MAIN:
                diagnostic_figure(res, ref, os.path.join(out_dir, "figures", fname.replace(".wav", ".png")))
                print(f"{fname:22s} video={ref:>4}  estimate={res.rates['welch', 'best']:5.1f} "
                      f"({res.rates['welch', 'best_from']})  HR={res.hr_bpm:5.1f}")
            base = dict(file=fname, subject=sid, condition=cond, ref_bpm=ref,
                        dataset="development" if sid in DEV_SUBJECTS else "test",
                        envelope=env, harmonic_check=int(hc),
                        duration_s=round(res.duration_s, 1), trimmed_start_s=round(res.start_offset_s, 1),
                        clip_pct=round(100 * res.clip_frac, 2), hr_bpm=round(res.hr_bpm, 1),
                        n_beats=res.n_beats, bad_intervals=res.n_bad_intervals,
                        amp_outliers=res.n_amp_outliers)
            for (est, method), rate in res.rates.items():
                if method == "best_from":
                    continue
                q = res.sqi.get((est, method), np.nan)
                rows.append(dict(base, estimator=est, method=method, rate_bpm=round(rate, 2),
                                 sqi=round(q, 3) if np.isfinite(q) else np.nan,
                                 best_from=res.rates.get((est, "best_from")) if method == "best" else ""))

    with open(os.path.join(out_dir, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(paths)} recordings, results in {out_dir}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
