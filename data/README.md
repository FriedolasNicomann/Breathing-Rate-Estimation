# Data

The raw recordings are **not stored in Git**, because they are large and contain participant data. They are shared within the team via <!-- TODO: link to shared drive / Teams folder -->.

To run the code, put the `.wav` files into `data/raw/` on your own computer.

## File naming

```
<Participant>_<condition>_<video breaths per minute>.wav
```

Example: `Adam_still_14.wav`

- **Conditions:** `still` (quiet breathing, seated), `metronome` (paced breathing, 6/min), `exercise` (directly after light exercise)
- **Video breaths per minute:** number of breaths counted in the reference video over the recording (about 60 s). Leave the number out if it has not been counted yet.

## metadata.csv

One row per recording. Fill in the date, sensor position and any problems (noise, movement, clipping, silence) for every new measurement.

## Recording settings

- PCG: 48 kHz, 16-bit, mono WAV, about 60 s per condition
- Reference: smartphone video of the chest, recorded at the same time; sync tap at the start
- Keep the input gain low enough that the signal never reaches full scale (no clipping)
