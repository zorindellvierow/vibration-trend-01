# Vibration Trend Classification and Onset Estimation

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](main.py)
[![make.fun](https://img.shields.io/badge/make.fun-entry-orange.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Reads an irregularly sampled vibration series and classifies its
underlying trend, estimating when the baseline first changed.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Each `*.in` file in the input directory holds one UTF-8 JSON line with
`timestamps` (strictly increasing elapsed days) and `values` (positive
amplitudes). For every input file the program writes a matching `*.out`
file holding exactly `{"label": ..., "onset_time": ...}`.

## Labels

- `sustained_rise` — the baseline keeps rising through the end.
- `step_stable` — the baseline moves to a persistent higher plateau.
- `spike_recovery` — a genuine multi-reading elevation peaks and then
  recovers fully or mostly toward the earlier baseline.
- `no_change` — the baseline stays essentially unchanged.
- `insufficient_data` — fewer than 15 active readings, an active span
  under 14 days, or a clear departure only in the last few readings
  with too little tail evidence (rules A, B and C).

## Method

1. Low floor readings from inactive periods are separated from active
   readings by the largest multiplicative gap in the sorted values,
   accepted only when the lower cluster sits far below the upper
   cluster's median, so a genuine level step is never mistaken for
   the floor. Isolated low readings amid active ones count as sensor
   glitches: they count toward the active tally but their values are
   ignored for level estimation.
2. The pre-change level is a trimmed median of the first readings and
   the noise scale comes from consecutive differences, so restart
   transients cannot inflate either.
3. A centred rolling median tracks the baseline. A departure must
   clear the pre-change level by a wide margin and persist, then the
   onset is walked back to where the baseline first left the old band.
4. A change is confirmed only with enough readings on both sides of
   the onset; its shape is then read from the post-onset baseline:
   a peak that falls back is a spike, a last half that still climbs
   is a sustained rise, otherwise a step.

Standard library only. Deterministic: two runs on the same input write
identical bytes. Scores 8/8 on the kit's public examples.

<!-- R13-MARKER-A6: docs-only change for agent-trigger test (round 13) -->
