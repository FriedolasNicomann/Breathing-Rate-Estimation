"""
pcg_resp.py - Breathing rate estimation from PCG recordings.

BSP project 2026, topic 8: "Breathing Rate Estimation from PCG Signals Using Reference
Video Measurements".

Every step follows the BSP flow chart from the lectures (filtering, event detection,
feature extraction):
    1. Load WAV, cut leading/trailing digital silence, measure clipping.
    2. Anti-alias filter and downsample to 1 kHz (L06, aliasing).
    3. Butterworth band-pass 20-150 Hz, zero phase (L04, filter classes).
    4. Envelope of the heart sounds: local energy with a Hanning window (L05).
    5. Beat detection: heart period from the autocorrelation, then find_peaks with a
       minimum distance (L05, decision rules).
    6. Outliers: beat intervals far from the local median, amplitudes beyond
       5 * median(|x| / 0.6745) (the robust threshold from L10, spike sorting).
    7. Respiratory surrogates at 4 Hz:
         AM - heart sound amplitude per beat
         FM - beat-to-beat interval (respiratory sinus arrhythmia)
         BW - slow envelope (loudness)
         LF - raw signal below 1 Hz (sensor pressure / chest movement)
    8. Breathing rate from each surrogate with three estimators:
         Welch periodogram (L06, non-parametric)
         AR spectrum, Yule-Walker / autocorrelation method (L06, parametric)
         peak counting in the time domain (L05, decision rule on the surrogate)
    9. Fusion: the surrogate with the highest quality index (main result), the median of
       the surrogates above SQI_MIN, or the first principal component of all
       surrogates (L10, PCA).
   10. Harmonic check: if the spectrum also has a clear peak at half the chosen
       frequency, the half frequency is taken (Fourier series harmonics, L06).

Libraries: NumPy (Harris et al., 2020), SciPy (Virtanen et al., 2020).
References: Rangayyan (2002) Biomedical Signal Analysis; Sornmo and Laguna (2005)
Bioelectrical Signal Processing; Charlton et al. (2018) IEEE Rev. Biomed. Eng. 11:2-20
for the AM/FM/BW respiratory modulations.
"""

from __future__ import annotations

import wave
from dataclasses import dataclass, field

import numpy as np
from scipy import linalg, signal
from scipy.interpolate import interp1d

FS_WORK = 1000            # Hz, working rate for heart sounds
FS_RESP = 4               # Hz, rate of the respiratory surrogates
RESP_BAND = (0.08, 0.75)  # Hz, about 5 to 45 breaths/min
HS_BAND = (20, 150)       # Hz, heart sound band
SQI_MIN = 0.35            # minimum quality index for a surrogate to enter the median fusion
AR_ORDER = 20             # AR model order, chosen on the development set (sweep 4-40)
HARM_RATIO = 0.5          # sub-harmonic peak must reach this fraction of the main peak
HARM_DIVS = (2, 3, 4)     # check f/2, f/3 and f/4 for the true breathing peak
METHODS = ["AM", "FM", "BW", "LF"]
ESTIMATORS = ["welch", "ar", "count"]


# ---------------------------------------------------------------- loading
def load_wav(path: str) -> tuple[np.ndarray, int]:
    with wave.open(path) as w:
        fs, n, ch, sw = w.getframerate(), w.getnframes(), w.getnchannels(), w.getsampwidth()
        if sw != 2:
            raise ValueError(f"{path}: only 16-bit PCM supported (got {8*sw}-bit)")
        x = np.frombuffer(w.readframes(n), dtype=np.int16).astype(float) / 32768.0
    if ch > 1:
        x = x.reshape(-1, ch)[:, 0]
    return x, fs


def trim_silence(x: np.ndarray, fs: int, thr: float = 1e-4) -> tuple[np.ndarray, float]:
    active = np.flatnonzero(np.abs(x) > thr)
    if active.size == 0:
        return x[:0], 0.0
    return x[active[0]:active[-1] + 1], active[0] / fs


def clipping_fraction(x: np.ndarray, level: float = 0.99) -> float:
    return float(np.mean(np.abs(x) >= level))


def downsample(x: np.ndarray, fs: int, fs_out: int = FS_WORK) -> np.ndarray:
    g = np.gcd(fs, fs_out)
    return signal.resample_poly(x, fs_out // g, fs // g)


# ---------------------------------------------------------------- filters
def bandpass(x, fs, lo, hi, order=4):
    sos = signal.butter(order, [lo, hi], btype="band", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x)


def lowpass(x, fs, fc, order=4):
    sos = signal.butter(order, fc, btype="low", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x)


# ---------------------------------------------------------------- envelopes
def local_energy_envelope(x: np.ndarray, fs: int, win_s: float = 0.04) -> np.ndarray:
    win = signal.windows.hann(int(win_s * fs))
    env = np.convolve(x ** 2, win / win.sum(), mode="same")
    return (env - env.mean()) / (env.std() + 1e-12)


def hilbert_envelope(x: np.ndarray, fs: int, win_s: float = 0.04) -> np.ndarray:
    env = np.abs(signal.hilbert(x))
    win = signal.windows.hann(int(win_s * fs))
    env = np.convolve(env, win / win.sum(), mode="same")
    return (env - env.mean()) / (env.std() + 1e-12)


def shannon_envelope(x: np.ndarray, fs: int, win_s: float = 0.04) -> np.ndarray:
    # kept only to reproduce the first version of the pipeline
    xn = x / (np.max(np.abs(x)) + 1e-12)
    se = -(xn ** 2) * np.log(xn ** 2 + 1e-12)
    win = int(win_s * fs)
    env = np.convolve(se, np.ones(win) / win, mode="same")
    return (env - env.mean()) / (env.std() + 1e-12)


ENVELOPES = {"local_energy": local_energy_envelope, "hilbert": hilbert_envelope,
             "shannon": shannon_envelope}


# ---------------------------------------------------------------- beats
def heart_period_prior(env: np.ndarray, fs: int) -> float:
    e = env - env.mean()
    ac = signal.correlate(e, e, mode="full", method="fft")[len(e) - 1:]
    ac /= ac[0]
    lo, hi = int(fs * 60 / 180), int(fs * 60 / 40)
    pk, _ = signal.find_peaks(ac[lo:hi])
    if pk.size == 0:
        return 60 / 75
    best = pk[np.argmax(ac[lo:hi][pk])] + lo
    # S1-S2 gives a peak at half the period, prefer the double lag if it is almost as strong
    if 2 * best < hi and ac[2 * best] > 0.8 * ac[best]:
        best *= 2
    return best / fs


def detect_beats(env: np.ndarray, fs: int, period: float) -> np.ndarray:
    pk, _ = signal.find_peaks(env, distance=int(0.6 * period * fs),
                              prominence=0.5 * np.std(env))
    return pk


def valid_intervals(t_beats: np.ndarray, tol: float = 0.3) -> np.ndarray:
    ibi = np.diff(t_beats)
    if ibi.size < 5:
        return np.ones_like(ibi, bool)
    med = signal.medfilt(ibi, kernel_size=min(9, ibi.size // 2 * 2 - 1))
    return (np.abs(ibi - med) <= tol * med) & (ibi > 60 / 180) & (ibi < 60 / 40)


def robust_outliers(x: np.ndarray, k: int = 5, n_sigma: float = 5.0):
    """Replace values whose distance from the local median is above n_sigma * median(|d|) / 0.6745."""
    y = x.copy()
    flagged = np.zeros_like(x, bool)
    for i in range(len(x)):
        seg = x[max(0, i - k):min(len(x), i + k + 1)]
        med = np.median(seg)
        sigma = np.median(np.abs(seg - med)) / 0.6745
        if sigma > 0 and abs(x[i] - med) > n_sigma * sigma:
            y[i] = med
            flagged[i] = True
    return y, flagged


# ---------------------------------------------------------------- surrogates
def to_resp_signal(t: np.ndarray, v: np.ndarray, t_end: float) -> np.ndarray:
    # grid on multiples of 1/FS_RESP, so all surrogates share the same time axis
    tt = np.arange(np.ceil(t[0] * FS_RESP), np.floor(min(t[-1], t_end) * FS_RESP) + 1) / FS_RESP
    if len(tt) < FS_RESP * 15:
        return np.array([])
    y = interp1d(t, v, kind="cubic")(tt)
    y = signal.detrend(y)
    return bandpass(y, FS_RESP, *RESP_BAND, order=2)


def slow_component(x: np.ndarray, fs: int) -> np.ndarray:
    y = signal.resample_poly(lowpass(x, fs, 1.0), 1, fs // FS_RESP)
    return bandpass(y, FS_RESP, *RESP_BAND, order=2)


# ---------------------------------------------------------------- rate estimators
def welch_spectrum(y: np.ndarray, fs: float):
    nper = min(len(y), int(32 * fs))
    f, P = signal.welch(y, fs, nperseg=nper, nfft=max(4096, nper))
    return f, P


def ar_spectrum(y: np.ndarray, fs: float, order: int = AR_ORDER, nfft: int = 4096):
    """AR spectrum with the autocorrelation (Yule-Walker) method."""
    y = y - y.mean()
    r = np.correlate(y, y, mode="full")[len(y) - 1:len(y) + order] / len(y)
    a = linalg.solve_toeplitz(r[:order], r[1:order + 1])
    sigma2 = r[0] - np.dot(a, r[1:order + 1])
    w, h = signal.freqz([np.sqrt(max(sigma2, 1e-20))], np.r_[1, -a], worN=nfft, fs=fs)
    return w, np.abs(h) ** 2


def band_peak(f, P, harmonic_check=True):
    """Peak in RESP_BAND, quality index, and the optional sub-harmonic correction."""
    m = (f >= RESP_BAND[0]) & (f <= RESP_BAND[1])
    f, P = f[m], P[m]
    k = int(np.argmax(P))
    sqi = float(P[np.abs(f - f[k]) <= 0.03].sum() / P.sum())
    fk = f[k]
    if harmonic_check:
        for n in HARM_DIVS:
            sub = np.abs(f - f[k] / n) <= 0.02
            if not sub.any() or f[k] / n < RESP_BAND[0]:
                continue
            j = np.flatnonzero(sub)[np.argmax(P[sub])]
            is_peak = 0 < j < len(P) - 1 and P[j] >= P[j - 1] and P[j] >= P[j + 1]
            if is_peak and P[j] >= HARM_RATIO * P[k]:
                fk = min(fk, f[j])
    return 60 * fk, sqi, f, P


def count_breaths(y: np.ndarray, fs: float) -> float:
    """Count respiratory cycles: peaks at least 1.3 s apart with a prominence threshold."""
    if y.size == 0:
        return np.nan
    pk, _ = signal.find_peaks(y, distance=int(1.3 * fs), prominence=0.5 * np.std(y))
    if len(pk) < 2:
        return np.nan
    return 60 * (len(pk) - 1) / ((pk[-1] - pk[0]) / fs)


def estimate(y: np.ndarray, fs: float, estimator: str, harmonic_check: bool):
    if y.size == 0:
        return np.nan, 0.0, None, None
    if estimator == "count":
        return count_breaths(y, fs), np.nan, None, None
    f, P = welch_spectrum(y, fs) if estimator == "welch" else ar_spectrum(y, fs)
    return band_peak(f, P, harmonic_check)


def first_principal_component(ys: list[np.ndarray], starts: list[int]) -> np.ndarray:
    """First PC of the surrogates; starts = first grid sample of each, used to align them in time."""
    ok = [(y, s) for y, s in zip(ys, starts) if y.size]
    if not ok:
        return np.array([])
    s0 = max(s for _, s in ok)
    ys = [y[s0 - s:] for y, s in ok]
    n = min(len(y) for y in ys)
    X = np.column_stack([(y[:n] - y[:n].mean()) / (y[:n].std() + 1e-12) for y in ys])
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    return X @ vt[0]


# ---------------------------------------------------------------- full pipeline
@dataclass
class Result:
    name: str
    duration_s: float
    start_offset_s: float
    clip_frac: float
    hr_bpm: float
    n_beats: int
    n_bad_intervals: int
    n_amp_outliers: int
    rates: dict = field(default_factory=dict)   # (estimator, method) -> breaths/min
    sqi: dict = field(default_factory=dict)     # (estimator, method) -> quality 0..1
    debug: dict = field(default_factory=dict)


def analyse(path: str, name: str | None = None, envelope: str = "hilbert",
            harmonic_check: bool = True) -> Result:
    x_raw, fs_raw = load_wav(path)
    x_raw, offset = trim_silence(x_raw, fs_raw)
    clip = clipping_fraction(x_raw)
    x = downsample(x_raw, fs_raw, FS_WORK)
    fs = FS_WORK
    dur = len(x) / fs

    hs = bandpass(x, fs, *HS_BAND)
    env = ENVELOPES[envelope](hs, fs)
    period = heart_period_prior(env, fs)
    pk = detect_beats(env, fs, period)
    t_b = pk / fs
    ok_int = valid_intervals(t_b)
    amp, amp_flag = robust_outliers(env[pk])

    ibi = np.diff(t_b)
    t_mid = (t_b[:-1] + t_b[1:]) / 2
    surrog = {
        "AM": to_resp_signal(t_b, amp, dur),
        "FM": to_resp_signal(t_mid[ok_int], ibi[ok_int], dur) if ok_int.sum() > 10 else np.array([]),
        "BW": slow_component(env, fs),
        "LF": slow_component(x, fs),
    }
    start = {"AM": int(np.ceil(t_b[0] * FS_RESP)), "BW": 0, "LF": 0,
             "FM": int(np.ceil(t_mid[ok_int][0] * FS_RESP)) if ok_int.sum() > 10 else 0}
    surrog["PCA"] = first_principal_component([surrog[k] for k in METHODS], [start[k] for k in METHODS])

    rates, sqis, spectra = {}, {}, {}
    for est in ESTIMATORS:
        for key, y in surrog.items():
            r, q, f, P = estimate(y, FS_RESP, est, harmonic_check)
            rates[est, key], sqis[est, key], spectra[est, key] = r, q, (f, P)
        if est != "count":
            ok = [k for k in METHODS if np.isfinite(rates[est, k])]
            good = [rates[est, k] for k in ok if sqis[est, k] >= SQI_MIN]
            rates[est, "median"] = float(np.median(good)) if good else np.nan
            best = max(ok, key=lambda k: sqis[est, k]) if ok else None
            rates[est, "best"] = rates[est, best] if best else np.nan
            sqis[est, "best"] = sqis[est, best] if best else 0.0
            rates[est, "best_from"] = best
        else:
            vals = [rates[est, k] for k in METHODS if np.isfinite(rates[est, k])]
            rates[est, "median"] = float(np.median(vals)) if vals else np.nan

    return Result(
        name=name or path, duration_s=dur, start_offset_s=offset, clip_frac=clip,
        hr_bpm=60 * (len(pk) - 1) / (t_b[-1] - t_b[0]) if len(pk) > 1 else np.nan,
        n_beats=len(pk), n_bad_intervals=int((~ok_int).sum()),
        n_amp_outliers=int(amp_flag.sum()), rates=rates, sqi=sqis,
        debug=dict(x=x, hs=hs, env=env, pk=pk, t_b=t_b, surrogates=surrog, spectra=spectra),
    )
