# Vibration Trend Classification and Onset Estimation

Entry for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty ($20 in USDC).

`main.py` (pure Python 3 standard library, no third-party packages, no
network access) reads one UTF-8 JSON line per case from `MAKEFUN_INPUT_DIR`
(default `/input`) — `{"timestamps": [...], "values": [...]}` — and writes
one UTF-8 JSON line per case, `{"label": ..., "onset_time": ...}`, to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

## Labels

- `sustained_rise` — the level departs upward and keeps climbing
- `step_stable` — the level steps up and settles at a new plateau
- `spike_recovery` — a brief elevation that returns to the old baseline
- `no_change` — no confirmed departure
- `insufficient_data` — too few active readings, too short an active span,
  or a departure only at the very end (the brief's rules A, B and C)

## Method

All analysis is in log10 space, because amplitudes span orders of magnitude
and the changes are multiplicative.

1. **Floor separation.** Inactive "floor" readings (very low values logged
   while the machine is off) sit in a narrow absolute band at least 0.8 dex
   below the top level, so they are separated from active readings by level.
2. **Glitch removal.** A reading far from the median of its active
   neighbours is an isolated sensor glitch; it is dropped for level work but
   its timestamp still counts for the data-sufficiency rules.
3. **Rules A and B.** Fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data`.
4. **Upper envelope.** A trailing 75th percentile over the last 21 readings
   tracks the baseline's own level: daily/weekly cycles and recurring
   operating levels sit below it, and a brief restart transient (a few
   readings) can never lift the 75th percentile of 21. The baseline level is
   a low quantile of the early envelope — every departure in this task goes
   up, so the baseline is the low edge of the early envelope.
5. **Departure.** The first index where the envelope crosses above the
   baseline band (base + max(0.07 dex, 2.5 sigma)) and stays clearly above
   it for the next few readings. The search starts once the envelope window
   is full: a short window at the very start of a series is
   transient-dominated.
6. **Onset.** Walk back in the raw series from the crossing to the last
   reading still inside the baseline band (base + 2 sigma). The trigger is
   already known to be a sustained departure, so the walk-back stops at the
   departure's own foot.
7. **Confirmation.** A departure counts only with at least 6 readings
   spanning at least 10 days before the onset and at least 7 readings
   spanning at least 14 days at or after it; otherwise it is
   `insufficient_data` (the brief's ambiguous zone).
8. **Classification.** A spike is a peak the series comes back down from:
   the envelope peaked well above where it ends, and the raw level just
   after the peak is back near the baseline. Otherwise the departure is a
   rise when the late post-onset level sits well above the early post-onset
   level (measured a week after the onset, so a finite ramp has settled),
   and a step when it does not.

## Results

Scores 100/100 on the kit's 8 public examples (8/8 cases pass the official
checker, including the exact reference onset for the rise and the step).

## Run it

```sh
MAKEFUN_INPUT_DIR=./examples/input MAKEFUN_OUTPUT_DIR=./out python3 main.py
```
