[![Vibration Trend Classification and Onset Estimation](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ruri08219/vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ruri08219/vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A standard-library-only Python 3.13 solver for make.fun's
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
bounty ($20 in USDC). It reads one UTF-8 JSON line per `.in` file
(`{"timestamps": [...], "values": [...]}`) and writes the matching `.out`
(`{"label": ..., "onset_time": ...}`), classifying each series as
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or
`insufficient_data`, with the onset where the baseline first departs.

How it works (all in log space, on a 7-wide rolling median of the active
readings): inactive floor readings are cut by a log-gap plus time-structure
test; rules A/B (too few or too short an active span) give
`insufficient_data`; the tallest local peaks are tested for a spike that
recovers; the best single split is confirmed as a step only when both
operating levels shift and the confirmed-change margins hold; a sustained
rise needs the end well above the start with both levels rising and the
series still rising at the end; a short tail-only departure is rule C.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3.13 main.py
```

Referral code: `e2sxs7f4`
