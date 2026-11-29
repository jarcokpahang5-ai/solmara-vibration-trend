#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case: {"timestamps": [...], "values": [...]}
from MAKEFUN_INPUT_DIR (default /input), and writes one JSON line
{"label": ..., "onset_time": ...} per case to MAKEFUN_OUTPUT_DIR
(default /output), using the same file stem.

Pure Python standard library. No network access.

Method (all analysis in log10 space, because amplitudes span orders
of magnitude and the changes are multiplicative):
  1. Separate inactive "floor" readings (very low values logged while
     the machine is off) from active readings.
  2. Drop isolated sensor glitches for level estimation, but keep
     their timestamps for the data-sufficiency rules.
  3. Apply the brief's insufficiency rules A (fewer than 15 active
     readings) and B (active span under 14 days).
  4. Track the upper envelope E of the active level (a trailing
     75th percentile), which is immune to daily/weekly cycles and
     to the machine's recurring operating levels. A departure is a
     sustained move of E away from its early baseline; a brief
     restart transient cannot move it.
  5. Check the departure is confirmed (enough readings on both
     sides, enough span); a departure that only shows as a short
     tail is rule C, hence insufficient_data.
  6. Classify the confirmed departure as sustained_rise,
     step_stable or spike_recovery from the post-onset trajectory.
"""

import json
import math
import os
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# --- tunables (dex = decades in log10) -------------------------------------
FLOOR_GAP = 0.8        # floor readings sit this far below the top level
FLOOR_ABS = -0.75      # ... and never above this absolute log10 value
GLITCH_DEX = 0.5       # a reading this far from its neighbours is a glitch
ENV_WIN = 21           # readings in the trailing envelope window
BASE_N = 15            # readings used for the early baseline level
CROSS_MIN = 0.07       # envelope rise counted as a departure
SPIKE_DROP = 0.12      # peak-to-end drop counted as a recovery
MIN_PRE_READINGS = 6   # confirmation: readings strictly before onset
MIN_PRE_SPAN = 10.0    # confirmation: days spanned before onset
MIN_POST_READINGS = 7  # confirmation: readings at/after onset
MIN_POST_SPAN = 14.0   # confirmation: days spanned at/after onset
RULE_A_MIN = 15        # rule A: at least this many active readings
RULE_B_MIN_SPAN = 14.0  # rule B: active span of at least this many days
TAIL_ELEV = 0.15       # tail elevation counted as a clear departure
TAIL_MAX_N = 5         # rule C: at most this many elevated tail readings
TAIL_MAX_DAYS = 7.0    # rule C: departure-to-end span under this


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def mad(xs, center):
    return median([abs(x - center) for x in xs])


def solve(t, v):
    """Return (label, onset_time) for one series."""
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    y = [math.log10(x) if x > 0 else -9.0 for x in v]

    # 1. Floor readings: far below the top level of the series, and
    #    never above a low absolute band (the floor is a fixed low
    #    value, while a real baseline can be anywhere above it).
    ys = sorted(y)
    top = median(ys[int(0.9 * (n - 1)):])
    thr = min(top - FLOOR_GAP, FLOOR_ABS)
    active = [i for i in range(n) if y[i] > thr]

    # 2. Rules A and B on active readings (glitches still count here).
    if len(active) < RULE_A_MIN:
        return "insufficient_data", None
    if t[active[-1]] - t[active[0]] < RULE_B_MIN_SPAN:
        return "insufficient_data", None

    # 3. Glitch removal for level work: a reading far from the median
    #    of its active neighbours is an isolated sensor glitch.
    clean = []
    m = len(active)
    for k, i in enumerate(active):
        lo = max(0, k - 3)
        hi = min(m, k + 4)
        neigh = [y[active[j]] for j in range(lo, hi) if j != k]
        if neigh and abs(y[i] - median(neigh)) > GLITCH_DEX:
            continue
        clean.append(i)
    if len(clean) < RULE_A_MIN:
        return "insufficient_data", None

    ct = [t[i] for i in clean]
    cy = [y[i] for i in clean]

    # 4. Upper envelope: trailing 75th percentile over the last
    #    ENV_WIN readings. Cycles and recurring levels sit below it;
    #    the baseline's own level is what it tracks. The window is
    #    21 readings on purpose: a restart transient lasts only a
    #    few readings, so it can never lift the 75th percentile of
    #    21 -- an 11-reading window let a five-reading transient at
    #    the very start of a series lift the envelope above a real
    #    step. It stays trailing (not centred): a centred window
    #    looks ahead and fires the trigger before the departure.
    #    Near the start of the series the trailing window is short,
    #    so the trigger search below starts only once the window is
    #    full -- a short window is transient-dominated there.
    env = []
    for k in range(len(clean)):
        lo = max(0, k - ENV_WIN + 1)
        env.append(quantile(cy[lo:k + 1], 0.75))
    base_n = min(30, len(clean))
    # the baseline level is a LOW quantile of the early envelope,
    # taken from the first full-window values (k >= ENV_WIN):
    # every departure in this task goes UP, so the baseline is
    # the low edge of the early envelope. A mode would be fooled
    # when the departure itself dominates the window (a long spike
    # fills it with tightly clustered high values); a restart
    # transient at the very start lifts the first envelope values,
    # which is why the window starts once the envelope is full.
    # The scatter comes from the values near the baseline only.
    base_lo = min(ENV_WIN, len(clean))
    base_hi = min(base_lo + 30, len(clean))
    base = quantile(env[base_lo:base_hi], 0.25) if base_hi > base_lo else quantile(env[:base_n], 0.25)
    inliers = [x for x in env[base_lo:base_hi] if abs(x - base) <= 0.06]
    sig = max(0.015, mad(inliers, base)) if inliers else 0.015
    # the end level is the upper level of the last raw readings,
    # not the envelope: after a long gap the envelope window still
    # holds the spike, so the envelope end would look elevated
    # even after a full recovery.
    end_level = quantile(cy[-min(BASE_N, len(clean)):], 0.75)
    peak = max(env)
    cross = base + max(CROSS_MIN, 2.5 * sig)

    # 5. Find the departure: the first index where the envelope
    #    crosses above the baseline band and stays clearly above
    #    it for the next few readings. The persistence test is
    #    what rejects a baseline wobble or a cycle crest: those
    #    come back down within a few readings, a real departure
    #    does not. The search starts once the envelope window is
    #    full: a short window at the very start of the series is
    #    transient-dominated, and a transient's envelope tail lasts
    #    a full window after it ends. A departure before that is
    #    still caught, because the envelope stays elevated and the
    #    walk-back below finds its true foot.
    onset_idx = None
    for k in range(min(ENV_WIN + 9, len(clean)), len(clean)):
        if env[k] <= cross:
            continue
        nxt = env[k + 1:min(len(clean), k + 6)]
        if len(nxt) >= 3 and median(nxt) > base + 0.05:
            onset_idx = k
            break
    if onset_idx is None:
        # No sustained departure: check rule C (a clear elevation
        # only at the very end) before calling it no_change.
        return tail_check(t, active, ct, cy, base, sig)

    # 6. Locate the onset: walk back in the raw series from the
    #    crossing to the last reading still inside the baseline
    #    band (base + 2 sigma). The trigger is already known to be
    #    a sustained departure, so the walk-back stops at the
    #    departure's own foot -- it cannot run through a wobble,
    #    because the wobble's readings sit inside the band.
    # A spike is a peak the series comes back down from: the
    #    envelope peaked well above where it ends, AND the raw
    #    level just after the peak is back near the baseline. A
    #    step with an overshoot fails the second test (its
    #    post-peak level is the new plateau, not the baseline).
    #    Both levels use the raw series: after a long gap the
    #    envelope window still holds the spike, so envelope levels
    #    after the peak would look elevated even after a recovery.
    peak_i = max(range(len(clean)), key=lambda i: env[i])
    post_peak = cy[peak_i + 5:peak_i + 15]
    post_peak_level = median(post_peak) if post_peak else end_level
    is_spike = (peak - end_level > SPIKE_DROP
                and post_peak_level - base < 0.18)
    j = onset_idx
    while j > 0 and cy[j - 1] > base + 2.0 * sig:
        j -= 1
    onset = 0.5 * ((ct[j - 1] if j > 0 else ct[j]) + ct[j])

    # Confirmation: readings and span on both sides of the onset.
    pre_idx = [i for i in range(len(clean)) if ct[i] < onset]
    post_idx = [i for i in range(len(clean)) if ct[i] >= onset]
    pre_span = (ct[pre_idx[-1]] - ct[pre_idx[0]]) if len(pre_idx) >= 2 else 0.0
    post_span = (ct[post_idx[-1]] - ct[post_idx[0]]) if len(post_idx) >= 2 else 0.0
    if (len(pre_idx) < MIN_PRE_READINGS or pre_span < MIN_PRE_SPAN
            or len(post_idx) < MIN_POST_READINGS or post_span < MIN_POST_SPAN):
        # A departure with too little data behind it is not a
        # confirmed change: rule C and the ambiguous zone both land
        # here as insufficient_data.
        return "insufficient_data", None

    # 7. Classify the confirmed departure from the envelope path.
    if is_spike:
        return "spike_recovery", onset
    post_env = [env[i] for i in post_idx]
    # the early post level, measured a week after the onset so a
    # finite ramp has settled, against the late level.
    early = [env[i] for i in post_idx if 7.0 <= ct[i] - onset <= 21.0]
    early_level = median(early) if early else median(post_env[:7])
    late_level = median(post_env[-7:]) if len(post_env) >= 7 else median(post_env)
    # rise: the end sits well above the early post-onset level.
    if late_level > early_level + 0.12:
        return "sustained_rise", onset
    return "step_stable", onset


def tail_check(t, active, ct, cy, base, sig):
    """Rule C: a clear upward departure only at the very end.

    Returns insufficient_data when the tail shows 2-5 elevated
    active readings whose departure-to-end span is under 7 days;
    otherwise no_change. A decaying tail is a restart transient,
    not a departure.
    """
    # the tail departure: the earliest index from which every reading
    # stays clearly above the baseline to the end of the series.
    j0 = None
    for j in range(len(ct) - 1, -1, -1):
        if cy[j] <= base + TAIL_ELEV:
            break
        j0 = j
    if j0 is None:
        return "no_change", None
    tail_n = len(ct) - j0
    if tail_n < 2:
        return "no_change", None
    # a tail that decays back toward the baseline is a transient
    if cy[-1] < cy[j0] - 0.1:
        return "no_change", None
    if tail_n > TAIL_MAX_N:
        # many elevated readings but too short a span to confirm:
        # ambiguous, not a confirmed change.
        return "insufficient_data", None
    # rule C time condition, on full active timestamps (glitches
    # included), as the brief prescribes.
    t_last = t[active[-1]]
    t_first = ct[j0]
    t_pre = ct[j0 - 1] if j0 > 0 else ct[0]
    if t_last - 0.5 * (t_pre + t_first) < TAIL_MAX_DAYS:
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        try:
            with open(os.path.join(in_dir, fn), "r", encoding="utf-8") as f:
                data = json.loads(f.read())
            t = data["timestamps"]
            v = data["values"]
            label, onset = solve(t, v)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
