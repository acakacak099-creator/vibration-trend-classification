#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input) and
writes one JSON line per matching .out file in MAKEFUN_OUTPUT_DIR
(default /output).  Pure Python 3.13 standard library, deterministic.

Method (all work in log space, values span orders of magnitude):
  1. Drop low "floor" readings (inactive periods log a much lower level):
     the largest gap in the sorted log-values cuts the floor off, but
     only when the gap is a valid floor candidate (its lower value under
     the overall median, or a large share above it with a big gap), the
     gap is over 0.4 in log, and either it is large (> 1.5) or the low
     cluster is interleaved in time with the rest (a real step's low
     level is one time block, floor readings are scattered through the
     series).  Both sides of a candidate gap must hold >= 3 readings, so
     a single extreme glitch below the floor cannot hijack the cut.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  3. Median-of-5 smoothing kills isolated glitches (even two in a row);
     noise comes from local residuals of the raw log series.
  4. A two-segment linear regression over the smoothed log series finds
     the change region (a step shows as a level jump, a gradual rise as a
     rising post segment).  A change counts only if the level jump, or
     the post segment's own total rise, clears a noise-adaptive threshold.
     A local-shift scan (median of 7 readings after k vs 7 before it)
     finds a spike's start, since the regression split can land after a
     spike: a line fits the flat recovered tail better than the bump.
  5. Onset is refined by walking back from the split to the first
     sustained departure from the local pre-change level (median of the
     10 readings just before, which tracks the baseline's slow drift),
     then pinning it to the first two consecutive raw readings above
     that level, so gradual rises are dated where they start, not where
     they get big.
  6. The change is confirmed only with >= 6 readings spanning >= 10 days
     before onset and >= 7 readings spanning >= 14 days after it; an
     unconfirmed change, and a short elevated tail at the very end
     (rule C), mean insufficient_data.
  7. Post-onset shape decides the label: late third still above the
     early third -> sustained_rise; the post segment's peak (highest
     5-reading median) well above its late third while the late third
     sits near the baseline -> spike_recovery; otherwise a new stable
     plateau -> step_stable.
"""

import json
import math
import os


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def floor_cut(t, y):
    """Indices of readings that are NOT floor readings.

    Take the largest gap in the sorted log-values.  A gap only counts as
    a floor cut when it sits below the series' typical level (its lower
    value under the overall median) or, for a mostly-floor series whose
    median sits in the floor, when a large share (>= 15%) lies above it
    and the gap is large: this keeps a gap above the active bulk (a few
    upward glitches sitting far above everything else) from cutting the
    whole series off.  Cut there only when the gap is over 0.4 in log
    and either large (> 1.5, a factor of ~4.5; the steps in this bounty
    family are smaller than that) or the low cluster is interleaved in
    time with the rest: a step's early level occupies one time block,
    floor readings are scattered through the whole series.
    """
    n = len(y)
    order = sorted(range(n), key=lambda i: y[i])
    vals = [y[i] for i in order]
    med_all = median(vals)
    best_gap = 0.0
    best_k = -1
    for k in range(n - 1):
        # A gap only separates a floor cluster when both sides hold at
        # least 3 readings: a single extreme glitch below the floor
        # otherwise hijacks the cut (its gap to the floor is large) and
        # the floor block itself survives the cut.
        if k + 1 < 3 or n - (k + 1) < 3:
            continue
        g = vals[k + 1] - vals[k]
        if g <= 0.4:
            continue
        above_share = (n - (k + 1)) / n
        if vals[k] < med_all or (above_share >= 0.15 and g > 1.5):
            if g > best_gap:
                best_gap = g
                best_k = k
    if best_k < 0:
        return list(range(n))
    low = set(order[:best_k + 1])
    high = set(order[best_k + 1:])
    if best_gap > 1.5:
        return sorted(high)
    lo_t = [t[i] for i in low]
    hi_t = [t[i] for i in high]
    overlap = min(max(lo_t), max(hi_t)) - max(min(lo_t), min(hi_t))
    span = t[-1] - t[0]
    if span > 0 and overlap > 0.3 * span:
        return sorted(high)
    return list(range(n))


def smooth5(a):
    """Median-of-5 filter; kills one- and two-point glitches, keeps steps."""
    n = len(a)
    if n < 5:
        return list(a)
    out = [0.0] * n
    out[0] = median(a[0:3])
    out[1] = median(a[0:4])
    out[-2] = median(a[-4:])
    out[-1] = median(a[-3:])
    for i in range(2, n - 2):
        out[i] = median(a[i - 2:i + 3])
    return out


def robust_sigma(ya):
    """Noise scale from local residuals of the raw log series."""
    n = len(ya)
    if n < 5:
        return 0.05
    res = []
    for i in range(n):
        lo = max(0, i - 2)
        hi = min(n, i + 3)
        res.append(abs(ya[i] - median(ya[lo:hi])))
    s = 1.4826 * median(res)
    return min(max(s, 0.02), 0.5)


def prefix_sums(t, y):
    n = len(t)
    st = [0.0] * (n + 1)
    sy = [0.0] * (n + 1)
    stt = [0.0] * (n + 1)
    sty = [0.0] * (n + 1)
    syy = [0.0] * (n + 1)
    for i in range(n):
        st[i + 1] = st[i] + t[i]
        sy[i + 1] = sy[i] + y[i]
        stt[i + 1] = stt[i] + t[i] * t[i]
        sty[i + 1] = sty[i] + t[i] * y[i]
        syy[i + 1] = syy[i] + y[i] * y[i]
    return st, sy, stt, sty, syy


def seg_fit(a, b, st, sy, stt, sty, syy):
    """Least-squares line over indices [a, b); returns (slope, intercept, sse)."""
    n = b - a
    if n == 0:
        return 0.0, 0.0, 0.0
    sx = st[b] - st[a]
    syyv = syy[b] - syy[a]
    sy_ = sy[b] - sy[a]
    stt_ = stt[b] - stt[a]
    sty_ = sty[b] - sty[a]
    den = n * stt_ - sx * sx
    if abs(den) < 1e-12:
        inter = sy_ / n
        return 0.0, inter, syyv - 2.0 * inter * sy_ + n * inter * inter
    slope = (n * sty_ - sx * sy_) / den
    inter = (sy_ - slope * sx) / n
    sse = (syyv - 2.0 * inter * sy_ - 2.0 * slope * sty_
           + n * inter * inter + 2.0 * inter * slope * sx
           + slope * slope * stt_)
    return slope, inter, max(sse, 0.0)


def _elevated(ys, j, sig):
    """Is the window starting at j a sustained departure?

    Judged against the median of the 10 readings just before j, which
    tracks the baseline's slow drift (a line fitted to the series' start
    cannot be trusted: a few early glitch readings bend it, and
    extrapolating it across the whole series turns a small slope error
    into a large level error).  Both the 5-reading window at j and the
    next 5-reading window must clear that local level by
    max(0.10, 2.5*sigma), so a lone glitch bump does not count.
    """
    m = len(ys)
    if j < 6 or j > m - 5:
        return False
    pre = median(ys[max(0, j - 10):j])
    thr = max(0.10, 2.5 * sig)
    if median(ys[j:j + 5]) <= pre + thr:
        return False
    w2 = ys[j + 5:j + 10]
    if len(w2) >= 3 and median(w2) <= pre + thr:
        return False
    return True


def refine_onset(ta, ys, ya, k, sig):
    """Index of the first elevated reading, refined from the split k.

    The regression split k is near the change but not on it: for a
    gradual rise it lands late, for a small step it can land early.
    First find the elevated region by scanning forward from k, then walk
    back down through the run of elevated windows to where the departure
    starts (searching forward from the series' start instead would trip
    on the baseline's slow drift).  Finally pin the onset to the first
    two consecutive raw readings above the local pre-change level, since
    a 5-reading median smears a sharp change backwards by a couple of
    readings.  Returns the index of the first elevated reading, or k
    when no elevated window is found near k.
    """
    m = len(ta)
    j_hi = None
    for j in range(k, min(m - 6, k + 25) + 1):
        if _elevated(ys, j, sig):
            j_hi = j
            break
    if j_hi is None:
        return k
    lo = max(6, k - 40)
    j = j_hi
    while j - 1 >= lo and _elevated(ys, j - 1, sig):
        j -= 1
    pre0 = median(ys[max(0, j - 10):j]) if j > 0 else ys[0]
    # The pin only walks forward from the walk-back's anchor, so a lower
    # threshold here cannot fire before the change: it just pins the
    # exact start of the elevation instead of lagging several days
    # behind a slow rise (the walk-back's 2.5 sigma threshold is what
    # guards against walking down into drift/noise).
    thr = max(0.08, 1.5 * sig)
    for e in range(j, min(m - 1, j + 20)):
        if ya[e] > pre0 + thr and ya[e + 1] > pre0 + thr:
            return e
    return j


def classify(t, v):
    y = [math.log(x) for x in v]
    keep = floor_cut(t, y)
    ta = [t[i] for i in keep]
    ya = [y[i] for i in keep]
    m = len(ta)
    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None
    ys = smooth5(ya)
    sig = robust_sigma(ya)

    # Candidate splits that could be a confirmed change: >= 6 readings
    # before, >= 7 after, pre-span >= 10 d, post-span >= 14 d.
    ks = []
    for k in range(6, m - 7 + 1):
        if ta[k - 1] - ta[0] >= 10.0 and ta[-1] - ta[k] >= 14.0:
            ks.append(k)
    if ks:
        st, sy, stt, sty, syy = prefix_sums(ta, ys)
        best = None
        for k in ks:
            _, _, s1 = seg_fit(0, k, st, sy, stt, sty, syy)
            _, _, s2 = seg_fit(k, m, st, sy, stt, sty, syy)
            sse = s1 + s2
            if best is None or sse < best[1]:
                best = (k, sse)
        k = best[0]
        s1, b1, _ = seg_fit(0, k, st, sy, stt, sty, syy)
        s2, b2, _ = seg_fit(k, m, st, sy, stt, sty, syy)
        ts = ta[k]
        level_jump = abs((b2 + s2 * ts) - (b1 + s1 * ts))
        post_rise = s2 * (ta[-1] - ts) if s2 > 0 else 0.0
        if level_jump > max(0.12, 4.0 * sig) or \
                post_rise > max(0.25, 4.0 * sig):
            # The regression split can land AFTER a spike: a line fits
            # the flat recovered tail better than the bump, so the split
            # prefers the spike's end.  A local-shift scan finds the
            # spike's start instead (the median of the 7 readings after
            # k against the 7 before it).  Use the earlier of the two
            # when they are close; a far-earlier candidate is drift.
            k_cand = None
            shift_thr = max(0.12, 3.0 * sig)
            for kc in range(7, m - 7):
                if median(ys[kc:kc + 7]) - median(ys[kc - 7:kc]) > shift_thr \
                        and median(ys[kc + 3:kc + 10]) - median(ys[kc - 4:kc + 3]) > shift_thr:
                    k_cand = kc
                    break
            k_start = k
            if k_cand is not None and 0 <= k - k_cand <= 40:
                k_start = k_cand
            j0 = refine_onset(ta, ys, ya, k_start, sig)
            # Confirmation: >= 6 readings spanning >= 10 d before onset,
            # >= 7 readings spanning >= 14 d at/after onset.
            if j0 < 6 or ta[j0 - 1] - ta[0] < 10.0 or \
                    m - j0 < 7 or ta[-1] - ta[j0] < 14.0:
                return "insufficient_data", None
            onset = 0.5 * (ta[j0 - 1] + ta[j0]) if j0 > 0 else ta[0]
            # Post-onset shape.  Compare the post segment's peak (the
            # highest 5-reading median in it) and its late third against
            # the pre-change baseline.  Thirds of the whole post segment
            # do not work for a spike: a spike lasting a few days is
            # drowned out by the long recovered tail that follows it, so
            # the early third's median sits at baseline and the spike
            # reads as a step.
            post = ys[j0:]
            third = max(1, len(post) // 3)
            early = median(post[:third])
            late = median(post[-third:])
            peak = early
            for p in range(0, max(1, len(post) - 4)):
                peak = max(peak, median(post[p:p + 5]))
            base = median(ys[:j0])
            shape_thr = max(0.30, 2.5 * sig)
            if late - early > shape_thr:
                return "sustained_rise", onset
            if peak - late > shape_thr and \
                    (late - base) < 0.6 * (peak - base):
                return "spike_recovery", onset
            return "step_stable", onset

    # No sustained change: rule C - a clear upward departure only at the
    # very end, 2 to 5 elevated active readings after excluding glitches.
    # Judged on the raw active values: smoothing would swallow a 2-reading
    # tail.  For r = 2 both readings must be elevated (a lone glitch does
    # not count); for r >= 3 the median does that job.
    for r in (2, 3, 4, 5):
        if m - r < 10:
            continue
        base_med = median(ya[:-r])
        if r == 2:
            tail = min(ya[-2:])
        else:
            tail = median(ya[-r:])
        if tail - base_med > max(0.4, 4.0 * sig):
            return "insufficient_data", None
    return "no_change", None


def run():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read().strip())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        pairs = sorted(zip(t, v))
        t = [p[0] for p in pairs]
        v = [p[1] for p in pairs]
        label, onset = classify(t, v)
        if onset is not None:
            onset = round(min(max(onset, t[0]), t[-1]), 4)
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    run()
