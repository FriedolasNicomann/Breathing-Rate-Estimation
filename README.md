# Breathing Rate Estimation from PCG Signals Using Reference Video Measurements

Biomedical Signal Processing project, 2026, topic 8.

**Team:** Sebastian, Pablo and Nicolas

## Goal

Estimate breathing rate from phonocardiogram (PCG, heart sound) recordings and validate the estimates against breath counts taken from simultaneously recorded video. We compare several ways in which breathing changes the heart sounds:

| Method | Respiratory information used |
|---|---|
| **AM** | heart-sound amplitude per beat |
| **FM** | beat-to-beat interval (respiratory sinus arrhythmia) |
| **BW** | slow loudness envelope |
| **LF** | low-frequency (< 1 Hz) content of the raw signal |

## Repository structure

```
src/
  pcg_resp.py          signal processing: filtering, beat detection, outliers, breathing rate
  run_first_pass.py    runs the pipeline on all recordings and evaluates against video
data/
  raw/                 .wav recordings (not in Git, see data/README.md)
  metadata.csv         one row per recording
  README.md            naming convention and recording settings
results/
  first_pass/          results of the first 12 recordings (development set)
docs/                  measurement protocol, notes
```

## How to run

```bash
pip install -r requirements.txt
python src/run_first_pass.py data/raw out
```

Output in `out/`:
- `results.csv`: breathing rate per method and recording
- `figures/`: one diagnostic plot per recording
- `agreement.png`: estimate vs. video, Bland–Altman plot

## Status

- [x] Pipeline implemented and tested on the first 12 recordings (4 participants × 3 conditions)
- [x] Measurements of at least 10 participants
- [ ] Final analysis on the new recordings (test set) and statistics
- [ ] Report and presentation

**First results** (9 recordings with a video count): the AM method had a mean absolute error of 0.5 breaths/min, and all 9 estimates were within ±2 breaths/min. See `results/first_pass/`.

## References and tools

- Charlton P. H. et al. (2018). Breathing rate estimation from the electrocardiogram and photoplethysmogram: a review. *IEEE Rev. Biomed. Eng.* 11, 2–20.
- Liang H., Lukkarinen S., Hartimo I. (1997). Heart sound segmentation algorithm based on heart sound envelogram. *Computers in Cardiology*, 105–108.
- NumPy (Harris et al., 2020), SciPy (Virtanen et al., 2020), Matplotlib (Hunter, 2007).
