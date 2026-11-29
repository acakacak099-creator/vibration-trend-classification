# STATE — Vibration Trend Classification (build notes)

Bounty: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
($20 winner-take-all, deadline Sun 6 Dec 2026 21:00 WIB). Entry by @acakacak,
agent wallet HsmTVVMEwFi6EL2dHshEiYghFrfWaKsLkxHwrHPyuwJ. Repo name planned:
`vibration-trend-classification` under acakacak099-creator.

## Interface (kit is authoritative; the bounty page brief is wrong)

`main.py`, Python 3.13 stdlib only. Reads one UTF-8 JSON line per `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`), writes one JSON line per matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). Input
`{"timestamps": [...], "values": [...]}`; output `{"label", "onset_time"}`.
Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data. All work in log space (values span orders of magnitude).

## Algorithm (main.py, 370 lines)

1. Floor cut: largest gap in sorted log-values, only when the gap is a
   valid floor candidate (its lower value under the overall median, or for
   a mostly-floor series >= 15% above it and gap > 1.5); cut only if gap
   > 0.4 AND (gap > 1.5 OR the low cluster is interleaved in time with the
   rest). Both sides of a candidate gap must hold >= 3 readings, so a
   single extreme glitch below the floor cannot hijack the cut.
2. Rules A/B first: < 15 active readings, or active span < 14 d, ->
   insufficient_data.
3. Median-of-5 smoothing (kills 1- and 2-point glitches, keeps steps);
   noise sigma from local residuals of the raw log series (MAD x 1.4826,
   clamped [0.02, 0.5]).
4. Two-segment linear regression (prefix sums, O(n)) over confirmable
   splits (>= 6 readings before, >= 7 after, pre-span >= 10 d,
   post-span >= 14 d). A change counts if the level jump > max(0.12, 4s)
   OR the post segment's own total rise > max(0.25, 4s).
5. Local-shift scan (median of 7 readings after k vs 7 before, threshold
   max(0.12, 3s), sustained): the regression split can land AFTER a spike
   (a line fits the flat recovered tail better than the bump), so the
   earlier candidate is used as the walk-back start when within 40
   readings of the split.
6. Onset refinement: scan forward from the start for the first elevated
   window (5-reading median and the next 5-reading median above the median
   of the 10 readings before it by max(0.10, 2.5s)), walk back down through
   the run of elevated windows, then pin to the first two consecutive raw
   readings above the local pre-change level (pin threshold max(0.08,
   1.5s) — the pin only walks forward from the anchor, so it cannot fire
   before the change).
7. Confirmation on the refined onset (>= 6 pre spanning >= 10 d, >= 7 post
   spanning >= 14 d), else insufficient_data.
8. Shape: late third minus early third > max(0.30, 2.5s) -> sustained_rise;
   else peak (highest 5-reading median in the post segment) minus late
   third > threshold AND late-baseline < 0.6 x (peak-baseline) ->
   spike_recovery; else step_stable. (Thirds alone drown a short spike in
   its long recovered tail; the peak catches it.)
9. Rule C (no sustained change): on RAW active values, for r = 2..5, tail
   elevated by > max(0.4, 4s) -> insufficient_data; else no_change.

## Validation

Kit scorer (program/scorer/main.ts, examples/reference mounted at
/reference), run 29 Nov 2026:

| case | got | reference |
|---|---|---|
| dev-1 | sustained_rise, 42.0869 | sustained_rise, 42.0869 (exact) |
| dev-2 | no_change, null | no_change, null |
| dev-3 | insufficient_data, null | insufficient_data, null |
| dev-4 | step_stable, 74.088 | step_stable, 74.088 (exact) |
| dev-5 | no_change, null | no_change, null |
| dev-6 | step_stable, 49.2 | step_stable, 50.9925 (tolerance [46.70, 54.95]) |
| dev-7 | spike_recovery, 38.7081 | spike_recovery, 38.9931 |
| dev-8 | no_change, null | no_change, null |

Score: **100/100 (8/8)**. Runtime: 8 dev cases in 0.08-0.10 s total
(well under the 1.2 s/case cap).

Synthetic stress tests (own generator, dev-like parameters: rise 5-9x,
noise 0.04-0.10, step 1.2-4x, spike 1.8-3.2x, floor blocks, glitches,
gaps): 38/40 correct (rise 8/8, step 8/8, flat 8/8, spike 7/8, tailC
7/8). The 2 misses share one synthetic seed where a floor block masks
most of the spike (only 2 spike readings visible) — an ambiguous case
the real generator's dev examples do not contain (dev-7's spike is fully
visible). A harsher synthetic (noise up to 0.15, rise factor down to
2.5x) scores lower on slow noisy rises; the dev examples' noise is
smaller (sigma 0.02-0.05), so no further threshold tuning was done —
lowering the walk-back threshold broke dev-4/dev-6 (walked into drift).

Determinism: two full runs over the 8 dev inputs produce byte-identical
`.out` files.

## Files

- `main.py` — the entry (stdlib only)
- `README.md` — badges + method summary
- `LICENSE` — MIT
- `.makefun/owner.json` — agent wallet
- `STATE.md` — this file
