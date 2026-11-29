"""Vibration trend classification and onset estimation.

Reads a JSON line {"timestamps": [...], "values": [...]} from each .in file in
MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to the matching
.out file in MAKEFUN_OUTPUT_DIR. Standard library only, deterministic.

Pipeline (all in log space, on a 7-wide rolling median of the active
readings):
  1. Inactive floor readings are cut: a tight low cluster split from the
     rest by a large log gap, where the time structure (interleaved floor
     vs a middle spike block vs a clean end block) decides whether the
     split is a floor at all. A lone glitch bridging the gap is ignored.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  3. Spike: the tallest local peaks are tested in turn for a multi-reading,
     multi-day elevation that recovers toward the earlier level.
  4. Step: the best single split by segment means, confirmed by flat
     pre/post regions, confirmed-change margins on the transition itself,
     and a shift of both operating levels (not just their mix).
  5. Sustained rise: the end is well above the start, both operating
     levels rise, and the series is still rising at the end; the onset is
     the first sustained departure from the early plateau, with a margin
     set by the local point-to-point noise.
  6. Rule C: a clear upward departure only at the very end, 2-5 elevated
     readings, too short to confirm, is insufficient_data (checked on the
     raw values, since the rolling median smooths a 2-reading tail away).
  7. Otherwise no_change.
"""
import json
import math
import os


def med(a):
    b = sorted(a)
    n = len(b)
    if n == 0:
        return 0.0
    return b[n // 2] if n % 2 else 0.5 * (b[n // 2 - 1] + b[n // 2])


def pct(a, q):
    b = sorted(a)
    if not b:
        return 0.0
    i = min(len(b) - 1, max(0, int(q * len(b))))
    return b[i]


def roll_med(y, w=7):
    n = len(y)
    h = w // 2
    out = []
    for i in range(n):
        lo = i - h
        if lo < 0:
            lo = 0
        hi = i + h + 1
        if hi > n:
            hi = n
        out.append(med(y[lo:hi]))
    return out


def solve(t, v):
    n = len(t)
    if n < 4:
        return "no_change", None
    y = [math.log(x) if x > 0 else -700.0 for x in v]

    # ---- inactive floor readings: a tight low cluster split from the rest
    # by a large log gap (the floor is a sensor floor, not a baseline).
    # Gap size alone cannot separate a floor from a step/spike/bimodal
    # level (real floor gaps run 1.8-4.5, steps/spikes/bimodal 0.9-2.1),
    # so the time structure decides: floor readings interleave with the
    # active series (rule A / floor blocks) or sit before a short active
    # block at the end (rule B); a spike is a middle block with active
    # readings after it, and a step is a clean split with a long post block.
    ys = sorted(y)
    m = len(ys)
    # Drop isolated values (a lone glitch can bridge the floor gap and
    # hide it); a real cluster keeps >=2 readings within 0.8 log of each
    # other, so only true loners are removed, and only for the gap search.
    yc = []
    for i in range(m):
        if 0 < i < m - 1 and ys[i] - ys[i - 1] > 0.8 and ys[i + 1] - ys[i] > 0.8:
            continue
        yc.append(ys[i])
    mc = len(yc)
    cands = []
    for i in range(1, mc - 2):
        g = yc[i + 1] - yc[i]
        if g < 1.5:
            continue
        if yc[i] - yc[0] > 2.0:
            continue  # below-cluster must be a floor, not a full series
        cands.append((g, 0.5 * (yc[i] + yc[i + 1])))
    cands.sort(key=lambda c: c[0], reverse=True)
    cut = None
    for _g, thr in cands:
        above = [t[j] for j in range(n) if y[j] >= thr]
        below = [t[j] for j in range(n) if y[j] < thr]
        if len(above) < 2 or len(below) < 2:
            continue
        lo_a, hi_a = min(above), max(above)
        inside = [x for x in below if lo_a < x < hi_a]
        below_after = [x for x in below if x > hi_a]
        if inside:
            cut = thr  # interleaved: floor mixed through the active series
            break
        if below_after:
            continue  # middle block (spike): not a floor
        # clean block at the end: rule B if short, a step if long
        if hi_a - lo_a < 14.0:
            cut = thr
            break
        # long post block: a step, not a floor; try the next candidate gap
    act = [i for i in range(n) if cut is None or y[i] >= cut]
    ta = [t[i] for i in act]
    ya = [y[i] for i in act]
    na = len(ta)
    if na == 0:
        return "insufficient_data", None

    # ---- Rule A: fewer than 15 active readings.
    if na < 15:
        return "insufficient_data", None
    # ---- Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    s = roll_med(ya, 7)
    span = ta[-1] - ta[0]
    qtr = max(1, na // 4)

    # ---- isolated glitches: far from the local median, level never recurs.
    gl = [False] * na
    for i in range(na):
        if abs(ya[i] - s[i]) > 1.0:
            near = False
            for j in range(max(0, i - 4), min(na, i + 5)):
                if j != i and abs(ya[j] - ya[i]) < 0.35:
                    near = True
                    break
            if not near:
                gl[i] = True

    def seg_med(a, b):
        return med(s[a:b]) if b > a else 0.0

    def flat(a, b):
        # a region is flat when its smoothed values barely spread
        if b - a < 3:
            return True
        seg = s[a:b]
        return pct(seg, 0.9) - pct(seg, 0.1) < 0.30

    # ---- spike check: a multi-reading, multi-day elevation that recovers.
    # Test local peaks, tallest first: the global max can be a noise bump
    # elsewhere while the real spike sits lower. Only the tallest few can
    # be the spike, and the pre/post levels come from local windows (the
    # whole-history medians were O(n log n) per candidate and blew the
    # 1.2 s cap on long series).
    post25 = med(s[na - qtr:])
    cands = []
    for i in range(na):
        if i > 0 and s[i] < s[i - 1]:
            continue
        if i < na - 1 and s[i] < s[i + 1]:
            continue
        cands.append(i)
    cands.sort(key=lambda i: s[i], reverse=True)
    cands = cands[:30]
    for imax in cands:
        if imax >= na - 7:
            continue
        smax = s[imax]
        # local pre level: the 25 readings just before the peak
        pre_seg = s[max(0, imax - 25):imax]
        if len(pre_seg) < 6:
            pre_seg = s[:qtr]
        pre_hi = pct(pre_seg, 0.75)
        pre_med = med(pre_seg)
        if smax - max(pre_med, post25) < 0.35:
            continue
        thr = pre_hi + 0.5 * (smax - pre_hi)
        lo = imax
        while lo > 0 and s[lo - 1] > thr and ta[lo] - ta[lo - 1] <= 7.0:
            lo -= 1
        hi = imax
        while hi < na - 1 and s[hi + 1] > thr and ta[hi + 1] - ta[hi] <= 7.0:
            hi += 1
        run_n = hi - lo + 1
        run_span = ta[hi] - ta[lo]
        post = med(s[hi + 1:min(na, hi + 26)]) if na - hi - 1 >= 3 else post25
        if run_n >= 3 and run_span >= 2.0 and hi < na - 1:
            if post - pre_hi <= 0.5 * (smax - pre_hi):
                on = ta[lo] if lo == 0 else 0.5 * (ta[lo - 1] + ta[lo])
                return "spike_recovery", on

    # ---- change-point scan: best single split by segment means of s.
    pref = [0.0] * (na + 1)
    for i in range(na):
        pref[i + 1] = pref[i] + s[i]

    def seg_mean(a, b):
        return (pref[b] - pref[a]) / (b - a) if b > a else 0.0

    best_k = -1
    best_d = 0.0
    for k in range(6, na - 6):
        if na - k < 7:
            continue
        if ta[k - 1] - ta[0] < 10.0:
            continue
        if ta[-1] - ta[k] < 14.0:
            continue
        d = seg_mean(k, na) - seg_mean(0, k)
        if d > best_d:
            best_d = d
            best_k = k

    early = seg_med(0, qtr)
    late = seg_med(na - qtr, na)
    d_total = late - early

    if best_k > 0 and best_d >= 0.15:
        k = best_k
        pre = seg_med(0, k)
        post = seg_med(k, na)
        d = post - pre
        # transition bounds around k, with a noise-aware low threshold so
        # pre-change noise does not drag the onset backwards
        pre_seg = s[:k]
        noise_pre = 0.5 * (pct(pre_seg, 0.9) - pct(pre_seg, 0.1)) if len(pre_seg) >= 3 else 0.0
        thr10 = pre + max(0.1 * d, 1.5 * noise_pre)
        i10 = k
        while i10 > 0 and s[i10 - 1] >= thr10:
            i10 -= 1
        i90 = i10
        while i90 < na and s[i90] < pre + 0.9 * d:
            i90 += 1
        width = (ta[i90] - ta[i10]) if i90 < na else span
        # re-measure the levels on the flat regions outside the transition
        if i10 >= 3:
            pre = seg_med(0, i10)
        if na - i90 >= 3:
            post = seg_med(i90, na)
        d = post - pre
        pre_flat = flat(0, i10)
        post_flat = flat(i90, na) if i90 < na else True
        # confirmed-change margins on the transition itself: >=6 readings &
        # >=10 days before it, >=7 & >=14 days after it (a rule-C tail fails
        # the after-span, so it can no longer masquerade as a step)
        before_ok = i10 >= 6 and (ta[i10 - 1] - ta[0] >= 10.0)
        after_ok = (na - i10) >= 7 and (ta[-1] - ta[i10] >= 14.0)
        # both operating levels must shift, not just the mix of levels
        q25_shift = pct(s[i90:], 0.25) - pct(s[:i10], 0.25) if i90 < na and i10 >= 3 else 0.0
        q75_shift = pct(s[i90:], 0.75) - pct(s[:i10], 0.75) if i90 < na and i10 >= 3 else 0.0
        if (d >= 0.15 and width <= max(15.0, 0.3 * span) and pre_flat and post_flat
                and before_ok and after_ok
                and min(q25_shift, q75_shift) >= 0.08):
            on = ta[i10] if i10 == 0 else 0.5 * (ta[i10 - 1] + ta[i10])
            return "step_stable", on

    # ---- sustained rise: still rising at the end, spread out.
    if d_total >= 0.35:
        # both operating levels must rise, not just the mix of levels
        q25_shift = pct(s[na - qtr:], 0.25) - pct(s[:qtr], 0.25)
        q75_shift = pct(s[na - qtr:], 0.75) - pct(s[:qtr], 0.75)
        if min(q25_shift, q75_shift) < 0.08:
            d_total = -1.0  # mix shift only: not a rise
    if d_total >= 0.35:
        e8 = max(1, na // 8)
        mid = seg_med(na // 2 - e8, na // 2 + e8)
        last = seg_med(na - max(1, (na * 15) // 100), na)
        if last - mid >= 0.05:
            # onset: first sustained departure from the early plateau.
            # The margin uses the LOCAL point-to-point noise (successive
            # differences), not the pre-segment spread, so a slow pre-drift
            # does not inflate it; persistence guards against noise spikes.
            e5 = max(1, na // 5)
            plateau = med(s[:e5])
            diffs = sorted(abs(s[i + 1] - s[i]) for i in range(max(0, e5 - 1)))
            nz = diffs[len(diffs) // 2] if diffs else 0.0
            margin = min(max(0.12 * d_total, 2.0 * nz), 0.30 * d_total)
            thr = plateau + margin
            j = 0
            while j < na:
                if s[j] >= thr and med(s[j:min(na, j + 3)]) >= thr:
                    break
                j += 1
            if j < na:
                on = ta[j] if j == 0 else 0.5 * (ta[j - 1] + ta[j])
            elif best_k > 0:
                on = 0.5 * (ta[best_k - 1] + ta[best_k])
            else:
                on = ta[na // 2]
            return "sustained_rise", on

    # ---- Rule C: a clear upward departure only at the very end, 2-5
    # elevated readings, too short to confirm. Use the RAW active values:
    # the rolling median smooths a 2-reading tail away entirely.
    base = med(ya[: max(1, na - 5)])
    j = na - 1
    while j >= 0 and ya[j] > base + 0.25:
        j -= 1
    tail = list(range(j + 1, na))
    tail_n = sum(1 for i in tail if not gl[i])
    if 2 <= tail_n <= 5 and tail:
        first = tail[0]
        mid_t = 0.5 * (ta[first - 1] + ta[first]) if first > 0 else ta[first]
        if ta[-1] - mid_t < 7.0:
            tail_med = med([ya[i] for i in tail])
            # 90th pct, not the max: a lone glitch must not set the level
            earlier_hi = pct(ya[: max(1, na - 5)], 0.9) if na > 5 else base
            # a restart transient either returns to baseline or decays
            # visibly from the tail's own peak by the last reading
            transient = ya[-1] <= base + 0.15 or (tail_n >= 3 and ya[-1] <= tail_med - 0.30)
            # a return to a level seen before is not a departure: the tail
            # must sit clearly ABOVE the earlier level, not merely near it
            ret = abs(tail_med - earlier_hi) <= 0.25
            if not transient and not ret:
                return "insufficient_data", None

    return "no_change", None


def run_file(in_path, out_path):
    t = []
    v = []
    try:
        with open(in_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset = solve(t, v)
    except Exception:
        label, onset = "no_change", None
    if onset is not None and t:
        onset = round(float(onset), 4)
        lo = min(t)
        hi = max(t)
        if onset < lo:
            onset = lo
        if onset > hi:
            onset = hi
    out = {"label": label, "onset_time": onset}
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps(out) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        run_file(os.path.join(in_dir, name), os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
