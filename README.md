# Vibration Trend Classification and Onset Estimation

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/acakacak099-creator/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/acakacak099-creator/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty "Vibration Trend Classification and Onset Estimation" — classify a vibration amplitude series (`sustained_rise` / `step_stable` / `spike_recovery` / `no_change` / `insufficient_data`) and estimate the onset time of a confirmed change.

`main.py` (Python 3.13, stdlib only) reads one JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line per matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Method (all in log space): drop low floor readings via the largest log-value gap; apply rules A/B for insufficient data; median-of-5 smoothing; two-segment regression to find the change region; a local-shift scan to catch a spike's start (the regression split lands after a spike); refine the onset by walking back to the first sustained departure from the local pre-change level; confirm with ≥6 readings spanning ≥10d before and ≥7 spanning ≥14d after onset; classify the post-onset shape (peak vs late third vs baseline); rule C for a short elevated tail at the very end.

Dev examples: 8/8, score 100/100 with the kit scorer. Deterministic (two runs byte-identical), ~0.01 s per case.

Made with [make.fun](https://make.fun/r/nyb7a5a2) — join with my referral link.
