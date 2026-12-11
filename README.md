# Breathing Rate Estimation from Phonocardiogram (PCG) Signals Using Reference Video Measurements

Biomedical Signal Processing (BSP) project, 2026, topic 8. Pázmány Péter Catholic University, Faculty of Information Technology and Bionics (PPKE ITK). Instructor: J. Hatvani.

**Team:** Pablo Rimoldi, Sebastian Urrea, Nicolas Friedmann

## Goal

We estimate the breathing rate from phonocardiogram (PCG, heart sound) recordings and check the estimates against breath counts taken from a video recorded at the same time. Breathing changes the heart sounds in a few ways, and we turn each of them into a respiratory signal:

| Surrogate | What it uses |
|---|---|
| **AM** | heart sound amplitude per beat |
| **FM** | beat-to-beat interval (respiratory sinus arrhythmia) |
| **BW** | slow loudness envelope |
| **LF** | low-frequency (< 1 Hz) content of the raw signal |
| **PCA** | first principal component of the four above |

The breathing rate of each surrogate is estimated with a Welch periodogram, an AR spectrum (Yule-Walker, order 20) and by counting peaks in the time domain. The main estimate takes the Welch rate of the surrogate with the best spectral quality index. A harmonic check is applied to every spectrum: if there is a clear peak at f/2, f/3 or f/4 with at least half the power of the main peak, the lowest of them is taken as the breathing rate. All methods come from the BSP lectures (filtering L04, envelope and event detection L05, spectral estimation L06, PCA L10).

## Repository structure

```
README.md            this file
report.pdf           project report
presentation.pptx    final presentation
src/
  pcg_resp.py        signal processing: filtering, envelope, beats, surrogates, rate estimators
  run_pipeline.py    runs the pipeline on all recordings, writes results.csv and one figure per file
  analysis.py        agreement with the video: tables, Bland-Altman, figures
  requirements.txt   Python packages
data/
  raw/               .wav recordings (not in Git, see data/README.md)
  metadata.csv       one row per recording
  README.md          naming convention and recording settings
results/
  first_pass/        first version of the pipeline, 12 development recordings
  full_dataset/      first version of the pipeline, all 30 recordings
  v2/                current pipeline, all 30 recordings, statistics and figures
docs/                measurement protocol
```

## How to run

```bash
pip install -r src/requirements.txt
python src/run_pipeline.py data/raw results/v2
python src/analysis.py results/v2 data/raw
```

## Dataset

10 subjects (anonymised as 01 to 10) x 3 conditions = 30 recordings of about 60 s, 48 kHz mono. All recordings were made standing. Conditions: standing still with quiet breathing (`stand`), paced breathing with a metronome at 6/min, and right after light exercise. The video breath count is in the file name, so all 30 recordings are labelled. The counts of subject 08 came later than the others; for its metronome recording the reference is the protocol rate of 6/min.

Subjects 02, 07, 08 and 09 were recorded first and used as **development set**: the parameters (envelope, fusion rule, AR order) were chosen on them only, when 9 of their 12 recordings had a video count. Subjects 01, 03, 04, 05, 06 and 10 are the **test set**. The test set is not fully blind: the first version of the pipeline had already been run on all 30 recordings (`results/full_dataset`), and the idea of the harmonic check came from the metronome errors of subjects 02 and 10 in that run.

## Results (current pipeline, `results/v2`)

| Set | n | MAE (breaths/min) | Bias | 95% limits of agreement | Within +-2/min |
|---|---|---|---|---|---|
| Development | 12 | 0.50 | -0.46 | -1.7 to 0.8 | 12/12 |
| Test | 18 | 1.09 | -0.32 | -4.1 to 3.4 | 14/18 |

On the test set the main estimate is better than every single surrogate (Welch AM 1.9, BW 2.7, FM 2.9, LF 3.5 breaths/min). The AR spectrum is worse than Welch and very sensitive to the model order. Peak counting is clearly worse (about 5 breaths/min). The biggest errors are one metronome recording where the second harmonic (12/min) wins, and two recordings of subject 06 (low heart rate, clipping during exercise).

Two checks against overfitting the development set. The first version (Shannon envelope, median fusion) had a test MAE of 1.03 (15/18 within 2/min): the current pipeline improved the development set (1.17 to 0.43) but not the test set. When the counts of subject 08 arrived, its metronome recording (6/min by protocol) was estimated at 23.9, about four times the true rate, and the development MAE went to 1.98. The harmonic check only looked at f/2, so we extended it to f/2, f/3 and f/4. This was tested on the development set only: the error there drops to 0.50 (12/12 within 2/min), and with this check the highest-SQI fusion is again the best configuration on the development set. The test MAE of the main estimate does not change (1.09). The wider check also moves some weak spectra to a wrong sub-harmonic (for example AM and BW of 04 standing, 20/min read as 5 to 7), so some single surrogates get worse on the test set; these are never the ones with the highest quality index. We had already seen the test results before this change, so the test set is not blind for it either. See `results/v2/summary_*.csv` and the figures there.

## References and tools

- Charlton P. H. et al. (2018). Breathing rate estimation from the electrocardiogram and photoplethysmogram: a review. *IEEE Rev. Biomed. Eng.* 11, 2-20.
- Charlton P. H. et al. (2016). An assessment of algorithms to estimate respiratory rate from the electrocardiogram and photoplethysmogram. *Physiol. Meas.* 37(4), 610-626.
- Klum M. et al. (2020). Wearable cardiorespiratory monitoring employing a multimodal digital patch stethoscope. *Sensors* 20(7), 2033.
- Liu Y. et al. (2024). RespEar: earable-based robust respiratory rate monitoring. arXiv:2407.06901.
- Natarajan A. et al. (2021). Measurement of respiratory rate using wearable devices and applications to COVID-19 detection. *npj Digit. Med.* 4, 136.
- Liang H., Lukkarinen S., Hartimo I. (1997). Heart sound segmentation algorithm based on heart sound envelogram. *Computers in Cardiology*, 105-108.
- Pan J., Tompkins W. J. (1985). A real-time QRS detection algorithm. *IEEE Trans. Biomed. Eng.* 32(3), 230-236.
- Welch P. D. (1967). The use of fast Fourier transform for the estimation of power spectra. *IEEE Trans. Audio Electroacoust.* 15(2), 70-73.
- Bland J. M., Altman D. G. (1986). Statistical methods for assessing agreement between two methods of clinical measurement. *Lancet* 1(8476), 307-310.
- Rangayyan R. M. (2002). *Biomedical Signal Analysis: A Case-Study Approach.* Wiley-IEEE Press.
- Sornmo L., Laguna P. (2005). *Bioelectrical Signal Processing in Cardiac and Neurological Applications.* Elsevier.
- BSP lectures L04-L06 and L10, Hatvani J., PPKE ITK, 2026.
- NumPy (Harris et al., 2020), SciPy (Virtanen et al., 2020), Matplotlib (Hunter, 2007), pandas (McKinney, 2010).
