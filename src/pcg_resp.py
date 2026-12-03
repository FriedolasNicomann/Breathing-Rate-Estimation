"""
pcg_resp.py - Breathing-rate estimation from PCG recordings (first-pass pipeline).

Biomedical Signal Processing project, topic 8:
"Breathing Rate Estimation from PCG Signals Using Reference Video Measurements"

Pipeline per recording
    1. Load WAV, trim leading/trailing digital silence, flag clipping.
    2. Downsample to 1 kHz.
    3. Heart-sound band-pass (20-150 Hz) -> Shannon-energy envelope.
    4. Beat detection: one dominant peak per cardiac cycle
       (heart-rate prior from the envelope autocorrelation).
    5. Beat-level outlier correction (interval + Hampel amplitude filter).
    6. Respiratory surrogate signals, resampled to 4 Hz:
         AM   - peak amplitude per beat        (respiratory-induced amplitude variation)
         FM   - beat-to-beat interval          (respiratory sinus arrhythmia)
         BW   - slow envelope / intensity      (respiratory-induced intensity variation)
         LF   - raw signal low-pass < 1 Hz     (chest-wall / sensor-pressure baseline)
    7. Breathing rate per surrogate: Welch spectral peak in 0.08-0.75 Hz,
       plus a quality index (fraction of band power around the peak).
    8. Fusion: median of the surrogates whose quality index passes a threshold.

Libraries: NumPy (Harris et al., 2020), SciPy (Virtanen et al., 2020),
Matplotlib (Hunter, 2007). Method framework for respiratory modulations follows
Charlton et al. (2018), "Breathing rate estimation from the electrocardiogram and
photoplethysmogram: a review", IEEE Rev. Biomed. Eng. 11:2-20.
Shannon-energy envelope: Liang et al. (1997), Computers in Cardiology.
"""

from __future__ import annotations

import wave
from dataclasses import dataclass, field

import numpy as np
from scipy import signal
from scipy.interpolate import interp1d

FS_WORK = 1000          # Hz, working sample rate for heart sounds
FS_RESP = 4             # Hz, sample rate of respiratory surrogate signals
RESP_BAND = (0.08, 0.75)  # Hz  ->  ~5 to 45 breaths/min
HS_BAND = (20, 150)     # Hz, heart-sound band (recordings contain ~nothing above 200 Hz)
SQI_MIN = 0.35          # minimum spectral quality index for a surrogate to enter fusion


# --------------------------------------------------------------------------- I/O
def load_wav(path: str) -> tuple[np.ndarray, int]:
    """Read a 16-bit PCM WAV (mono or first channel) as float in [-1, 1]."""
    with wave.open(path) as w:
        fs, n, ch, sw = w.getframerate(), w.getnframes(), w.getnchannels(), w.getsampwidth()
        if sw != 2:
            raise ValueError(f"{path}: only 16-bit PCM supported (got {8*sw}-bit)")
        x = np.frombuffer(w.readframes(n), dtype=np.int16).astype(float) / 32768.0
    if ch > 1:
        x = x.reshape(-1, ch)[:, 0]
    return x, fs


def trim_silence(x: np.ndarray, fs: int, thr: float = 1e-4) -> tuple[np.ndarray, float]:
    """Remove leading/trailing digital silence. Returns trimmed signal and start offset (s)."""
    active = np.flatnonzero(np.abs(x) > thr)
    if active.size == 0:
        return x[:0], 0.0
    return x[active[0]:active[-1] + 1], active[0] / fs


def clipping_fraction(x: np.ndarray, level: float = 0.99) -> float:
    return float(np.mean(np.abs(x) >= level))


def downsample(x: np.ndarray, fs: int, fs_out: int = FS_WORK) -> np.ndarray:
    """Polyphase resampling with anti-alias filter."""
    g = np.gcd(fs, fs_out)
    return signal.resample_poly(x, fs_out // g, fs // g)


# ------------------------------------------------------------- heart sounds
def bandpass(x, fs, lo, hi, order=4):
    sos = signal.butter(order, [lo, hi], btype="band", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x)


def lowpass(x, fs, fc, order=4):
    sos = signal.butter(order, fc, btype="low", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x)


def shannon_envelope(x: np.ndarray, fs: int, win_s: float = 0.04) -> np.ndarray:
    """Normalised Shannon-energy envelope (Liang et al., 1997)."""
    xn = x / (np.max(np.abs(x)) + 1e-12)
    se = -(xn ** 2) * np.log(xn ** 2 + 1e-12)
    win = int(win_s * fs)
    env = np.convolve(se, np.ones(win) / win, mode="same")
    return (env - env.mean()) / (env.std() + 1e-12)


def heart_period_prior(env: np.ndarray, fs: int) -> float:
    """Dominant cardiac period (s) from envelope autocorrelation, searched in 40-180 bpm."""
    e = env - env.mean()
    ac = signal.correlate(e, e, mode="full", method="fft")[len(e) - 1:]
    ac /= ac[0]
    lo, hi = int(fs * 60 / 180), int(fs * 60 / 40)
    pk, _ = signal.find_peaks(ac[lo:hi])
    if pk.size == 0:
        return 60 / 75
    best = pk[np.argmax(ac[lo:hi][pk])] + lo
    # guard against picking the S1-S2 half period: prefer the double lag if it is nearly as strong
    if 2 * best < hi and ac[2 * best] > 0.8 * ac[best]:
        best *= 2
    return best / fs


def detect_beats(env: np.ndarray, fs: int, period: float) -> np.ndarray:
    """One dominant envelope peak per cardiac cycle (sample indices)."""
    pk, _ = signal.find_peaks(env, distance=int(0.6 * period * fs),
                              prominence=0.5 * np.std(env))
    return pk


# ------------------------------------------------------ outlier handling
def correct_intervals(t_beats: np.ndarray, period: float, tol: float = 0.3):
    """Flag beat intervals deviating > tol from the local median or outside 40-180 bpm.

    Returns a boolean mask over intervals (True = valid)."""
    ibi = np.diff(t_beats)
    if ibi.size < 5:
        return np.ones_like(ibi, bool)
    med = signal.medfilt(ibi, kernel_size=min(9, ibi.size // 2 * 2 - 1))
    ok = (np.abs(ibi - med) <= tol * med) & (ibi > 60 / 180) & (ibi < 60 / 40)
    return ok


def hampel(x: np.ndarray, k: int = 5, n_sigma: float = 3.0):
    """Hampel filter: replace points beyond median +/- n_sigma * 1.4826 * MAD."""
    y = x.copy()
    flagged = np.zeros_like(x, bool)
    for i in range(len(x)):
        lo, hi = max(0, i - k), min(len(x), i + k + 1)
        med = np.median(x[lo:hi])
        mad = 1.4826 * np.median(np.abs(x[lo:hi] - med))
        if mad > 0 and abs(x[i] - med) > n_sigma * mad:
            y[i] = med
            flagged[i] = True
    return y, flagged


# ------------------------------------------------ respiratory surrogates
def to_resp_signal(t: np.ndarray, v: np.ndarray, t_end: float) -> np.ndarray:
    """Interpolate irregular beat-wise series to FS_RESP and band-pass to the breathing band."""
    tt = np.arange(t[0], min(t[-1], t_end), 1 / FS_RESP)
    if len(tt) < FS_RESP * 15:
        return np.array([])
    y = interp1d(t, v, kind="cubic")(tt)
    y = signal.detrend(y)
    return bandpass(y, FS_RESP, *RESP_BAND, order=2)


def rate_from_spectrum(y: np.ndarray, fs: float):
    """Breathing rate (breaths/min) from the Welch spectral peak and a spectral quality index.

    SQI = power within +/-0.03 Hz of the peak / total power in RESP_BAND."""
    if y.size == 0:
        return np.nan, 0.0, None, None
    nper = min(len(y), int(32 * fs))
    f, P = signal.welch(y, fs, nperseg=nper, nfft=max(4096, nper))
    m = (f >= RESP_BAND[0]) & (f <= RESP_BAND[1])
    f, P = f[m], P[m]
    k = np.argmax(P)
    sqi = P[np.abs(f - f[k]) <= 0.03].sum() / P.sum()
    return 60 * f[k], float(sqi), f, P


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
    rates: dict = field(default_factory=dict)   # method -> breaths/min
    sqi: dict = field(default_factory=dict)     # method -> quality 0..1
    fused: float = np.nan
    debug: dict = field(default_factory=dict)


def analyse(path: str, name: str | None = None) -> Result:
    x_raw, fs_raw = load_wav(path)
    x_raw, offset = trim_silence(x_raw, fs_raw)
    clip = clipping_fraction(x_raw)
    x = downsample(x_raw, fs_raw, FS_WORK)
    fs = FS_WORK
    dur = len(x) / fs

    hs = bandpass(x, fs, *HS_BAND)
    env = shannon_envelope(hs, fs)
    period = heart_period_prior(env, fs)
    pk = detect_beats(env, fs, period)
    t_b = pk / fs
    amp = env[pk]

    # --- outliers
    ok_int = correct_intervals(t_b, period)
    amp_c, amp_flag = hampel(amp)

    rates, sqis, spectra, surrog = {}, {}, {}, {}

    # AM: per-beat amplitude
    y_am = to_resp_signal(t_b, amp_c, dur)
    # FM: valid intervals only, placed at interval midpoints
    ibi = np.diff(t_b)
    t_mid = (t_b[:-1] + t_b[1:]) / 2
    y_fm = to_resp_signal(t_mid[ok_int], ibi[ok_int], dur) if ok_int.sum() > 10 else np.array([])
    # BW: slow envelope (intensity) -> decimate to FS_RESP
    env_slow = lowpass(env, fs, 1.0)
    y_bw = bandpass(signal.resample_poly(env_slow, 1, fs // FS_RESP), FS_RESP, *RESP_BAND, order=2)
    # LF: raw low-frequency content (sensor pressure / chest movement)
    x_lf = lowpass(x, fs, 1.0)
    y_lf = bandpass(signal.resample_poly(x_lf, 1, fs // FS_RESP), FS_RESP, *RESP_BAND, order=2)

    for key, y in {"AM": y_am, "FM": y_fm, "BW": y_bw, "LF": y_lf}.items():
        r, q, f, P = rate_from_spectrum(y, FS_RESP)
        rates[key], sqis[key] = r, q
        spectra[key], surrog[key] = (f, P), y

    good = [rates[k] for k in rates if sqis[k] >= SQI_MIN and np.isfinite(rates[k])]
    fused = float(np.median(good)) if good else np.nan

    return Result(
        name=name or path, duration_s=dur, start_offset_s=offset, clip_frac=clip,
        hr_bpm=60 * len(pk) / (t_b[-1] - t_b[0]) if len(pk) > 1 else np.nan,
        n_beats=len(pk), n_bad_intervals=int((~ok_int).sum()),
        n_amp_outliers=int(amp_flag.sum()), rates=rates, sqi=sqis, fused=fused,
        debug=dict(x=x, hs=hs, env=env, pk=pk, amp=amp_c, t_b=t_b,
                   surrogates=surrog, spectra=spectra),
    )
