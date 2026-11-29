#!/usr/bin/env python3
"""Classify the trend in one vibration series.

Reads the single JSON line in $MAKEFUN_INPUT_DIR/<id>.in —
{"timestamps": [...], "values": [...]} — and writes one JSON
line to $MAKEFUN_OUTPUT_DIR/<id>.out naming the series' shape:

    {"label": "sustained_rise", "onset_time": <number>}
    {"label": "step_stable",    "onset_time": <number>}
    {"label": "spike_recovery", "onset_time": <number>}
    {"label": "no_change"}
    {"label": "insufficient_data"}

Vocabulary (the contract's own): a reading is ACTIVE when its
value is strictly greater than zero. A CONFIRMED change has at
least 15 active readings spanning at least 14 days, at least 6
strictly before the onset spanning at least 10 days, and at
least 7 at or after the onset spanning at least 14 days; the
reported onset falls inside the closed interval between the
adjacent active readings bracketing the true onset (the
midpoint of that interval, or of the interval containing the
fitted departure time). insufficient_data takes precedence:
(A) fewer than 15 active readings, (B) the active span is
under 14 days, or (C) the only clear upward departure begins
at the very end, too late to confirm anything after it.

Method: after the precedence rules, look for a brief excursion
that returns to base (spike_recovery); otherwise fit three
two-segment models at every candidate change index — constant
then constant (a step), constant then a rising line (a hinge),
a line then a constant (drift into a step) — using prefix sums,
and take the best fit that clearly beats both a single constant
and a single line (a mere drift is no_change). A step whose
later segment stays level is step_stable; a hinge whose line
keeps rising to the end is sustained_rise.

Standard library only; deterministic.
"""

import json
import os
import sys

EPS = 1e-9


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


class Segments:
    """Prefix sums over the active points for O(1) segment fits."""

    def __init__(self, ts, vs):
        n = len(vs)
        self.n = n
        self.sv = [0.0] * (n + 1)
        self.svv = [0.0] * (n + 1)
        self.st = [0.0] * (n + 1)
        self.stt = [0.0] * (n + 1)
        self.stv = [0.0] * (n + 1)
        for i in range(n):
            t, v = ts[i], vs[i]
            self.sv[i + 1] = self.sv[i] + v
            self.svv[i + 1] = self.svv[i] + v * v
            self.st[i + 1] = self.st[i] + t
            self.stt[i + 1] = self.stt[i] + t * t
            self.stv[i + 1] = self.stv[i] + t * v

    def const_sse(self, a, b):
        """SSE of the best constant over points [a, b)."""
        m = b - a
        if m <= 0:
            return 0.0
        s = self.sv[b] - self.sv[a]
        return (self.svv[b] - self.svv[a]) - s * s / m

    def line_fit(self, a, b):
        """(slope, intercept, SSE) of the least-squares line on [a, b)."""
        m = b - a
        if m < 2:
            return 0.0, (self.sv[b] - self.sv[a]) if m == 1 else 0.0, self.const_sse(a, b)
        st = self.st[b] - self.st[a]
        sv = self.sv[b] - self.sv[a]
        stt = self.stt[b] - self.stt[a]
        stv = self.stv[b] - self.stv[a]
        svv = self.svv[b] - self.svv[a]
        den = m * stt - st * st
        if den <= EPS:
            return 0.0, sv / m, svv - sv * sv / m
        sl = (m * stv - st * sv) / den
        ic = (sv - sl * st) / m
        sse = svv - 2 * sl * stv - 2 * ic * sv + sl * sl * stt + 2 * sl * ic * st + m * ic * ic
        return sl, ic, max(sse, 0.0)

    def seg_mean(self, a, b):
        return (self.sv[b] - self.sv[a]) / (b - a) if b > a else 0.0


def classify(ts_all, vs_all):
    # Active readings only: value strictly greater than zero.
    pts = [(t, v) for t, v in zip(ts_all, vs_all) if v > 0]
    n = len(pts)
    # Rule A: too few active readings.
    if n < 15:
        return {"label": "insufficient_data"}
    ts = [p[0] for p in pts]
    vs = [p[1] for p in pts]
    # Rule B: active span under 14 days.
    if ts[-1] - ts[0] < 14 - EPS:
        return {"label": "insufficient_data"}

    seg = Segments(ts, vs)
    base = median(vs[: max(5, n // 4)])
    scale = max(abs(base), 1.0)
    diffs = [abs(vs[i + 1] - vs[i]) for i in range(n - 1)]
    noise = max(median(diffs), 0.02 * scale)
    high = base + max(4.0 * noise, 0.08 * scale)
    low = base + max(2.5 * noise, 0.04 * scale)

    def bracket_mid(k):
        """Midpoint of the interval bracketing a change at index k."""
        if k <= 0:
            return ts[0]
        if k >= n:
            return ts[-1]
        return 0.5 * (ts[k - 1] + ts[k])

    def bracket_containing(t):
        """Midpoint of the adjacent-reading interval containing t."""
        if t <= ts[0]:
            return ts[0]
        for i in range(1, n):
            if ts[i] >= t:
                return 0.5 * (ts[i - 1] + ts[i])
        return ts[-1]

    def confirmed(k):
        """The contract's confirmed-change gates for a change at index k."""
        if k < 6 or n - k < 7:
            return False
        if ts[k - 1] - ts[0] < 10 - EPS:
            return False
        if ts[-1] - ts[k] < 14 - EPS:
            return False
        return True

    # --- Rule C: a clear upward departure only at the very end. ---
    last_low = -1
    for i in range(n):
        if vs[i] <= low:
            last_low = i
    tail_start = last_low + 1
    if 0 < tail_start < n and n - tail_start >= 2:
        tail = vs[tail_start:]
        if (mean(tail) > high
                and median(vs[:tail_start]) <= low
                and tail_start >= 6
                and ts[-1] - ts[tail_start] < 7 - EPS):
            return {"label": "insufficient_data"}

    def spike_or_none():
        """A brief excursion that returns to base: the dominant
        run above the high line (a silence of over 10 days ends
        a run), at base before and back near base after."""
        runs = []
        i = 0
        while i < n:
            if vs[i] <= high:
                i += 1
                continue
            j = i
            dips = 0
            last_above = i
            while j < n:
                if j > i and ts[j] - ts[j - 1] > 10:
                    break
                if vs[j] > low:
                    last_above = j
                    dips = 0
                else:
                    dips += 1
                    if dips > 2:
                        break
                j += 1
            runs.append((i, last_above))
            i = max(j, i + 1)
        if not runs:
            return {"label": "no_change"}
        start, end = max(runs, key=lambda r: max(vs[r[0]:r[1] + 1]))
        exc = vs[start:end + 1]
        if end - start + 1 < 5:
            return {"label": "no_change"}
        if ts[end] - ts[start] > 45 + EPS:
            return {"label": "no_change"}
        if start < 3 or median(vs[:start]) > low:
            return {"label": "no_change"}
        after = vs[end + 1:]
        if len(after) < 3:
            return {"label": "no_change"}
        if median(after) > max(low, 0.7 * mean(exc)):
            return {"label": "no_change"}
        if mean(exc) < base + max(4 * noise, 0.12 * scale):
            return {"label": "no_change"}
        if not confirmed(start):
            return {"label": "no_change"}
        return {"label": "spike_recovery", "onset_time": bracket_mid(start)}

    # --- Two-segment change models. ---
    sse_const = seg.const_sse(0, n)
    _, _, sse_line = seg.line_fit(0, n)
    if sse_const <= EPS:
        return {"label": "no_change"}

    best = None  # (sse, kind, k)
    # Thin the candidate grid on very long series so the scan
    # stays fast; the prefix sums keep every fit O(1).
    grid = range(4, n - 3) if n <= 2500 else range(4, n - 3, -(-n // 2000))
    for k in grid:
        s_step = seg.const_sse(0, k) + seg.const_sse(k, n)
        sl2, ic2, sse_post_line = seg.line_fit(k, n)
        s_hinge = seg.const_sse(0, k) + sse_post_line
        _, _, sse_pre_line = seg.line_fit(0, k)
        s_drift = sse_pre_line + seg.const_sse(k, n)
        for kind, s in (("step", s_step), ("hinge", s_hinge), ("drift", s_drift)):
            if best is None or s < best[0]:
                best = (s, kind, k)
    s_best, kind, k = best
    # A change must clearly beat both no-change and a mere drift.
    change = None
    if s_best <= 0.72 * sse_const and s_best <= 0.85 * sse_line and confirmed(k):
        change = (kind, k)
    if change is None:
        return spike_or_none()
    kind, k = change

    if kind == "hinge":
        sl2, ic2, _ = seg.line_fit(k, n)
        rise = sl2 * (ts[-1] - ts[k])
        pre_level = seg.seg_mean(0, k)
        end_lift = mean(vs[-5:]) - mean(vs[:5])
        if (sl2 > 0 and rise > max(5 * noise, 0.08 * scale)
                and abs(pre_level - base) <= max(3 * noise, 0.05 * scale)
                and end_lift > max(6 * noise, 0.15 * scale)):
            # Onset: walk back from k to where a short moving
            # average first lifts clearly off the base level (a
            # gradual rise's fitted line alone starts too late).
            onset_idx = k
            j = max(0, k - 30)
            while j + 12 <= n:
                if (mean(vs[j:j + 6]) > base + 2 * noise
                        and mean(vs[j + 6:j + 12]) > base + 2 * noise):
                    onset_idx = j
                    break
                j += 1
            return {"label": "sustained_rise",
                    "onset_time": bracket_mid(onset_idx)}
        return spike_or_none()

    # step / drift: the later segment must sit clearly above the
    # earlier one and stay level.
    m1 = seg.seg_mean(0, k)
    m2 = seg.seg_mean(k, n)
    jump = m2 - m1
    if jump < max(5 * noise, 0.06 * scale):
        return spike_or_none()
    return {"label": "step_stable", "onset_time": bracket_mid(k)}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            record = json.loads(fh.readline())
        result = classify(record["timestamps"], record["values"])
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
