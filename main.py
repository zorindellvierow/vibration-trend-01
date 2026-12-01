#!/usr/bin/env python3
"""Classify a vibration series and estimate the onset of any change.

Reads every ``*.in`` file in MAKEFUN_INPUT_DIR (default ``/input``), each a
UTF-8 JSON line with ``timestamps`` and ``values`` (equal-length arrays),
and writes the matching ``*.out`` file in MAKEFUN_OUTPUT_DIR (default
``/output``) holding exactly ``{"label": ..., "onset_time": ...}``.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Standard library only; deterministic output.
"""

import json
import os

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return float(s[m])
    return 0.5 * (float(s[m - 1]) + float(s[m]))


def _mad_sigma(xs, centre):
    return 1.4826 * _median([abs(x - centre) for x in xs])


def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return "insufficient_data", None

    # ---- 1. Split low "floor" readings from active readings. ----
    # Floor readings sit far below the active baseline with nothing in
    # between, so the largest multiplicative gap between consecutive
    # sorted values marks the split.  A split is accepted only when the
    # gap is clear (>1.5x) and the lower cluster is far below the upper
    # cluster's median (<0.5x), so a genuine level step is never mistaken
    # for the floor.
    order = sorted(range(n), key=lambda i: vs[i])
    sv = [vs[i] for i in order]
    best_gap = 0.0
    best_k = -1
    for k in range(n - 1):
        if k + 1 > 0.85 * n:
            break
        lo = sv[k]
        hi = sv[k + 1]
        if lo <= 0:
            continue
        ratio = hi / lo
        if ratio > 1.5 and ratio > best_gap:
            upper_med = _median(sv[k + 1 :])
            lower_med = _median(sv[: k + 1])
            if lower_med < 0.3 * upper_med:
                best_gap = ratio
                best_k = k
    is_floor = [False] * n
    if best_k >= 0:
        for i in order[: best_k + 1]:
            is_floor[i] = True

    # ---- 2. Isolated low readings amid active ones are glitches: ----
    # they count as active readings (for the count/span rules) but their
    # values are ignored when estimating levels.
    is_active = [not f for f in is_floor]
    is_glitch = [False] * n
    for i in range(n):
        if is_floor[i]:
            prev_a = i > 0 and is_active[i - 1]
            next_a = i < n - 1 and is_active[i + 1]
            if prev_a and next_a:
                is_glitch[i] = True
                is_active[i] = True

    act_t = [ts[i] for i in range(n) if is_active[i]]

    # ---- Rules A and B (take precedence regardless of shape). ----
    if len(act_t) < 15:
        return "insufficient_data", None
    if act_t[-1] - act_t[0] < 14.0:
        return "insufficient_data", None

    # Level series: active, non-glitch readings in time order.
    a_t = [ts[i] for i in range(n) if is_active[i] and not is_glitch[i]]
    a_v = [vs[i] for i in range(n) if is_active[i] and not is_glitch[i]]
    m = len(a_t)
    if m < 8:
        a_t = list(act_t)
        a_v = [vs[i] for i in range(n) if is_active[i]]
        m = len(a_t)
        if m < 8:
            return "insufficient_data", None

    # ---- 3. Pre-change level and noise scale. ----
    # L0: median of the first readings, high side trimmed iteratively so
    # a restart transient cannot inflate it.  Sigma: from consecutive
    # differences (robust to level shifts and transients).
    k0 = min(15, max(8, m // 3))
    seg = list(a_v[:k0])
    l0 = _median(seg)
    for _ in range(3):
        mad = _mad_sigma(seg, l0)
        if mad <= 0:
            break
        cut = l0 + 2.0 * mad
        keep = [x for x in seg if x <= cut]
        if len(keep) < max(4, len(seg) // 2):
            break
        new = _median(keep)
        if new == l0:
            break
        l0 = new
        seg = keep
    if l0 <= 0:
        l0 = _median(a_v)
    diffs = [abs(a_v[i + 1] - a_v[i]) for i in range(m - 1)]
    sigma = _mad_sigma(diffs, 0.0) / (2.0 ** 0.5) if diffs else 0.0
    sigma = max(sigma, 0.02 * l0, 1e-12)

    # ---- 4. Rolling baseline (centred median of 5) and departure. ----
    w = 5
    half = w // 2
    base = []
    for i in range(m):
        base.append(_median(a_v[max(0, i - half) : min(m, i + half + 1)]))

    t_hi = l0 + max(3.0 * sigma, 0.15 * l0)
    onset_idx = -1
    for i in range(m - 2):
        if base[i] > t_hi and base[i + 1] > t_hi and base[i + 2] > t_hi:
            nxt = a_v[i + 1 : i + 8]
            if nxt and _median(nxt) > t_hi:
                onset_idx = i
                break

    if onset_idx < 0:
        # No sustained departure.  A clear elevation only in the last few
        # readings, with too little tail evidence, is insufficient data
        # (rule C); anything else is no change.
        tail = a_v[-5:]
        t_tail = l0 + max(4.0 * sigma, 0.20 * l0)
        if len(tail) >= 2 and _median(tail) > t_tail:
            t_elev = l0 + max(3.0 * sigma, 0.15 * l0)
            elev = [j for j in range(max(0, m - 5), m) if a_v[j] > t_elev]
            if 2 <= len(elev) <= 5:
                first_elev_t = a_t[elev[0]]
                pre = [t for t in act_t if t < first_elev_t]
                if pre:
                    mid = 0.5 * (pre[-1] + first_elev_t)
                    if act_t[-1] - mid < 7.0:
                        return "insufficient_data", None
                return "insufficient_data", None
        return "no_change", None

    # Onset: walk back from the first high-threshold crossing to where the
    # baseline first left the pre-change band (a lower threshold), so a
    # gradual rise is dated at its start, not at the crossing.  The walk
    # is capped so an unrelated earlier bump cannot drag it back.
    t_lo = l0 + max(2.0 * sigma, 0.08 * l0)
    j = onset_idx
    while j > 0 and onset_idx - j < 15:
        prev1 = base[j - 1]
        prev2 = base[j - 2] if j - 2 >= 0 else None
        if prev1 <= t_lo and (prev2 is None or prev2 <= t_lo):
            break
        j -= 1
    onset_pos = j
    t_on = float(a_t[onset_pos])

    # ---- 5. Confirmation requirements for a real change. ----
    pre = [t for t in act_t if t < t_on]
    post = [t for t in act_t if t >= t_on]
    if (
        len(pre) < 6
        or (len(pre) > 1 and pre[-1] - pre[0] < 10.0)
        or len(post) < 7
        or (len(post) > 1 and post[-1] - post[0] < 14.0)
    ):
        return "insufficient_data", None

    # ---- 6. Shape of the post-onset baseline. ----
    post_base = base[onset_idx:]
    end_b = _median(base[-5:])
    peak_b = max(post_base) if post_base else end_b
    if peak_b > 1.3 * max(end_b, 1e-12) and end_b < l0 + max(
        4.0 * sigma, 0.25 * l0
    ):
        return "spike_recovery", t_on

    # Least-squares line over the last half of the post-onset baseline.
    # The first half holds the transition itself: a step may climb a
    # finite ramp, and the ramp must not read as a continuing rise.  A
    # genuine rise keeps rising through the end, so its last half rises.
    post_n = m - onset_idx
    fit_from = onset_idx + post_n // 2
    xs = a_t[fit_from:]
    ys = base[fit_from:]
    k = len(xs)
    if k >= 3:
        mx = sum(xs) / k
        my = sum(ys) / k
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        slope = sxy / sxx if sxx > 0 else 0.0
        fit_start = my + slope * (xs[0] - mx)
        fit_end = my + slope * (xs[-1] - mx)
        if fit_end - fit_start > max(3.0 * sigma, 0.12 * l0):
            return "sustained_rise", t_on
    return "step_stable", t_on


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
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                data = json.loads(f.read())
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "insufficient_data", None
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()

# R29-MARKER-D3a: first push for thread persistent + second push test (round 29)

# R29-MARKER-D3b: SECOND push for thread persistent test (round 29)
