# Measurement protocol

## Setup
1. Participant wears a fitted T-shirt and stands for all three conditions.
2. The participant places the stethoscope head on the skin under the shirt, at the same chest position for every recording. Hold it in place with a chest strap.
3. Place the phone on a tripod, filming the chest from the side. The face is not in the frame.
4. Set the input gain so the loudest heart sounds stay well below full scale.

## Recording (per condition)
1. Start the audio recording and the video.
2. **Sync tap:** tap the stethoscope head once, visibly for the camera.
3. Record 60 s.
4. Stop both recordings and name the file (see `data/README.md`).

## Conditions (in this order)
| # | Condition | Instruction |
|---|---|---|
| 1 | still / stand | stand still and breathe normally |
| 2 | metronome | breathe in time with a metronome app at 6 breaths/min |
| 3 | exercise | 1–2 min of stair climbing or squats, then record immediately |

## After the session
- Count the breaths in each video and write the number into `data/metadata.csv` and the file name.
- Note anything unusual (movement, talking, coughing, noise) in the `notes` column.
