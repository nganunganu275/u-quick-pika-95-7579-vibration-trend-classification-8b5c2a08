import bisect
import json
import math
import os


def med(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def analyze(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    lv = [math.log(x) if x > 0 else -20.0 for x in v]

    # --- inactive floor split: largest gap in sorted log-values ---
    sl = sorted(lv)
    best_gap = 0.0
    thr = None
    for i in range(n - 1):
        gap = sl[i + 1] - sl[i]
        if gap > best_gap and n - (i + 1) >= 4:
            best_gap = gap
            thr = 0.5 * (sl[i] + sl[i + 1])
    if thr is not None and best_gap >= math.log(2.8):
        active = [x > thr for x in lv]
    else:
        active = [True] * n

    # isolated single low readings amid active ones count as glitches for A/B
    act_ab = list(active)
    i = 0
    while i < n:
        if not active[i]:
            j = i
            while j < n and not active[j]:
                j += 1
            if j - i == 1 and i > 0 and j < n and t[i] - t[i - 1] <= 3.0 and t[j] - t[i] <= 3.0:
                act_ab[i] = True
            i = j
        else:
            i += 1
    ab_t = [t[i] for i in range(n) if act_ab[i]]

    # Rule A / B
    if len(ab_t) < 15:
        return "insufficient_data", None
    if ab_t[-1] - ab_t[0] < 14.0:
        return "insufficient_data", None

    # --- cleaned active series: drop isolated glitches ---
    pts = [(t[i], lv[i]) for i in range(n) if active[i]]
    m = len(pts)
    glitch = [False] * m
    for i in range(m):
        neigh = [pts[j][1] for j in range(max(0, i - 2), min(m, i + 3)) if j != i]
        if len(neigh) >= 2:
            if abs(pts[i][1] - med(neigh)) > 0.65 and max(neigh) - min(neigh) < 0.65:
                glitch[i] = True
    pts = [p for i, p in enumerate(pts) if not glitch[i]]

    # --- drop short elevated bumps: runs of <=4 points spanning <=3 days
    # sitting well above the surrounding baseline on both sides ---
    changed = True
    while changed:
        changed = False
        for i in range(len(pts)):
            before = [p[1] for p in pts[max(0, i - 6):i]]
            after = [p[1] for p in pts[i + 4:i + 10]]
            if len(before) >= 2 and len(after) >= 2:
                ref = med(before + after)
                # only a true run start: the previous point is not elevated,
                # and the maximal elevated run is at most 4 points / 3 days
                if pts[i][1] > ref + 0.25 and (i == 0 or pts[i - 1][1] <= ref + 0.25):
                    k = 0
                    while i + k < len(pts) and pts[i + k][1] > ref + 0.25:
                        k += 1
                    if (1 <= k <= 4 and pts[i + k - 1][0] - pts[i][0] <= 3.0
                            and i + k < len(pts) and pts[i + k][1] <= ref + 0.25):
                        # rarity guard: a recurring operating level is not
                        # a transient, however bumpy it looks locally
                        bump_level = med([pts[j][1] for j in range(i, i + k)])
                        frac = sum(1 for p in pts if p[1] > bump_level - 0.15) / len(pts)
                        if frac <= 0.2:
                            del pts[i:i + k]
                            changed = True
                            break

    # --- drop restart transients: brief elevation right after a gap that decays ---
    changed = True
    while changed:
        changed = False
        for i in range(1, len(pts)):
            if pts[i][0] - pts[i - 1][0] > 4.0:
                nxt = [p[1] for p in pts[i + 4:i + 10]]
                if len(nxt) >= 3:
                    ref = med(nxt)
                    k = 0
                    while (i + k < len(pts) and k < 4 and pts[i + k][1] > ref + 0.22
                           and pts[i + k][0] - pts[i][0] <= 3.0):
                        k += 1
                    if k >= 1:
                        del pts[i:i + k]
                        changed = True
                        break

    if len(pts) < 8:
        return "insufficient_data", None
    pt = [p[0] for p in pts]

    # --- binning + smoothing (median within +-3 days) ---
    span = max(pt[-1] - pt[0], 1e-9)
    bw = max(span / 600.0, 0.05)
    groups = {}
    for tt, ll in pts:
        groups.setdefault(int((tt - pt[0]) / bw), []).append((tt, ll))
    bt = []
    bv = []
    for k in sorted(groups):
        g = groups[k]
        bt.append(med([x[0] for x in g]))
        bv.append(med([x[1] for x in g]))
    B = len(bt)
    # 70th percentile of the window tracks the upper operating level, so
    # recurring low/high operating regimes do not flip the baseline
    sm = []
    for i in range(B):
        lo = bisect.bisect_left(bt, bt[i] - 3.0)
        hi = bisect.bisect_right(bt, bt[i] + 3.0)
        seg = bv[lo:hi]
        if len(seg) < 5:
            seg = bv[max(0, i - 3):min(B, i + 4)]
        sm.append(quantile(seg, 0.7))

    resid = [bv[i] - sm[i] for i in range(B)]
    sigma = 1.4826 * med([abs(r - med(resid)) for r in resid])
    sigma = max(sigma, 0.02)

    # prefix sums for segment SSE on smoothed series
    P = [0.0] * (B + 1)
    P2 = [0.0] * (B + 1)
    for i in range(B):
        P[i + 1] = P[i] + sm[i]
        P2[i + 1] = P2[i] + sm[i] * sm[i]

    def sse(a, b):
        if b - a <= 0:
            return 0.0
        s = P[b] - P[a]
        return (P2[b] - P2[a]) - s * s / (b - a)

    def seg_mean(a, b):
        return (P[b] - P[a]) / (b - a) if b > a else 0.0

    def valid_split(s):
        # confirmed-change support: >=6 active before spanning >=10d,
        # >=7 at/after spanning >=14d
        pre_c = bisect.bisect_left(pt, bt[s])
        if pre_c < 6 or len(pt) - pre_c < 7:
            return False
        if pt[pre_c - 1] - pt[0] < 10.0:
            return False
        if pt[-1] - pt[pre_c] < 14.0:
            return False
        return True

    sse0 = sse(0, B)

    # --- best step split ---
    best_step = None
    for s in range(1, B):
        if not valid_split(s):
            continue
        c = sse(0, s) + sse(s, B)
        if best_step is None or c < best_step[0]:
            best_step = (c, s)

    def pre_local(s):
        # baseline just before the split (24-day window), robust to an
        # early operating-mix drift far from the change
        lo = bisect.bisect_left(bt, bt[s] - 24.0)
        seg = sm[lo:s]
        if len(seg) < 4:
            seg = sm[:s]
        return med(seg) if seg else sm[0]

    # --- best spike split (pre / elevated / recovery); the post segment
    # must actually recover toward the pre baseline ---
    best_spike = None
    for s in range(1, B):
        if not valid_split(s):
            continue
        base = sse(0, s)
        pre_l = pre_local(s)
        for e in range(s + 1, B):
            if bt[e - 1] - bt[s] < 1.5:
                continue
            mid_mu = seg_mean(s, e)
            if mid_mu - pre_l < 0.12:
                continue
            if seg_mean(e, B) - pre_l > 0.5 * (mid_mu - pre_l):
                continue
            c = base + sse(s, e) + sse(e, B)
            if best_spike is None or c < best_spike[0]:
                best_spike = (c, s, e)

    # --- best rise split: flat pre segment + linear post segment ---
    PX = [0.0] * (B + 1)
    PX2 = [0.0] * (B + 1)
    PXY = [0.0] * (B + 1)
    for i in range(B):
        PX[i + 1] = PX[i] + bt[i]
        PX2[i + 1] = PX2[i] + bt[i] * bt[i]
        PXY[i + 1] = PXY[i] + bt[i] * sm[i]

    def lin_sse(a, b):
        k = b - a
        if k < 3:
            return sse(a, b)
        sx = PX[b] - PX[a]
        sy = P[b] - P[a]
        sxx = PX2[b] - PX2[a] - sx * sx / k
        if sxx <= 0:
            return sse(a, b)
        sxy = PXY[b] - PXY[a] - sx * sy / k
        return sse(a, b) - sxy * sxy / sxx

    best_rise = None
    for s in range(1, B):
        if not valid_split(s):
            continue
        c = sse(0, s) + lin_sse(s, B)
        if best_rise is None or c < best_rise[0]:
            best_rise = (c, s)

    def refine_onset(s, pre_mu, delta_loc):
        if delta_loc > 0:
            thr_o = pre_mu + min(max(0.13, 0.30 * delta_loc), 0.6 * delta_loc)
        else:
            thr_o = pre_mu + 0.13
        i = s
        while i > 0 and sm[i - 1] > thr_o and bt[s] - bt[i - 1] <= 10.0:
            i -= 1
        return min(max(bt[i], t[0]), t[-1])

    # --- spike decision ---
    if best_spike is not None and best_step is not None:
        c_sp, s_sp, e_sp = best_spike
        pre_mu = pre_local(s_sp)
        mid_mu = seg_mean(s_sp, e_sp)
        post_mu = seg_mean(e_sp, B)
        rise = mid_mu - pre_mu
        mid_pts = bisect.bisect_left(pt, bt[e_sp]) - bisect.bisect_left(pt, bt[s_sp])
        se_mid = sigma * math.sqrt(1.0 / max(s_sp, 1) + 1.0 / max(e_sp - s_sp, 1))
        if (rise > max(0.15, 5.0 * se_mid)
                and post_mu - pre_mu < 0.45 * rise
                and c_sp < best_step[0] * 0.95
                and mid_pts >= 3
                and B - e_sp >= 2):
            return "spike_recovery", refine_onset(s_sp, pre_mu, rise)

    # --- step / sustained-rise decision ---
    if best_step is not None:
        c_st, s_st = best_step
        pre_mu = pre_local(s_st)
        # robust post level: median shift must agree, so a brief overshoot
        # or a few heavy-tail bins cannot fake a baseline change
        delta = med(sm[s_st:]) - pre_mu
        se = sigma * math.sqrt(1.0 / max(s_st, 1) + 1.0 / max(B - s_st, 1))
        if delta > max(0.12, 5.0 * se) and (sse0 - c_st) > 0.12 * max(sse0, 1e-9):
            post_n = B - s_st
            q = max(1, post_n // 5)
            # compare the end against mid-post (skipping any finite ramp
            # right after onset) so a ramped step is not read as a rise
            midpost = seg_mean(s_st + int(0.30 * post_n), s_st + int(0.55 * post_n))
            end_mu = seg_mean(B - q, B)
            rise_amt = end_mu - midpost
            mid_i = s_st + post_n // 2
            # last-half trend via end-vs-start of last half
            hq = max(1, (B - mid_i) // 3)
            rise_last = seg_mean(B - hq, B) - seg_mean(mid_i, mid_i + hq)
            if rise_amt > max(0.12, 4.0 * se) or rise_last > max(0.07, 3.5 * se):
                # onset: first sustained crossing of a small fraction of
                # the total rise above the pre-rise baseline
                s_r = best_rise[1] if best_rise is not None else s_st
                pre_r = med(sm[:s_r]) if s_r > 0 else pre_mu
                thr_r = pre_r + max(0.10, 0.08 * (end_mu - pre_r))
                onset = bt[s_r]
                lo_i = bisect.bisect_left(bt, bt[s_r] - 15.0)
                for i in range(lo_i, B):
                    if sm[i] > thr_r:
                        hi = bisect.bisect_right(bt, bt[i] + 7.0)
                        if med(sm[i:hi]) > thr_r:
                            onset = bt[i]
                            break
                return "sustained_rise", min(max(onset, t[0]), t[-1])
            delta_loc = seg_mean(s_st, min(s_st + 5, B)) - pre_mu
            return "step_stable", refine_onset(s_st, pre_mu, max(delta_loc, 0.1))

    # --- Rule C: clear upward departure only at the very end ---
    base_vals = [ll for tt, ll in pts if tt < pt[-1] - 7.0]
    if len(base_vals) >= 5:
        base = med(base_vals)
        thr_e = base + max(0.15, 3.0 * sigma)
        idx = len(pts) - 1
        k = 0
        while idx >= 0 and pts[idx][1] > thr_e:
            k += 1
            idx -= 1
        if 2 <= k <= 5 and idx >= 0:
            first_elev_t = pts[idx + 1][0]
            last_pre_t = pts[idx][0]
            # full active timestamps (before glitch removal) for the time rule
            pre_ab = [x for x in ab_t if x < first_elev_t]
            if pre_ab:
                last_pre_t = pre_ab[-1]
            if ab_t[-1] - 0.5 * (last_pre_t + first_elev_t) < 7.0:
                tail_level = med([pts[j][1] for j in range(idx + 1, len(pts))])
                # highest sustained level before the tail, from raw points
                # (smoothed bins near the tail would leak tail values back)
                cand = [p[1] for p in pts if p[0] < first_elev_t]
                if len(cand) >= 5:
                    earlier_max = max(med(cand[j:j + 5]) for j in range(len(cand) - 4))
                elif cand:
                    earlier_max = max(cand)
                else:
                    earlier_max = -1e9
                gap_before = first_elev_t - last_pre_t
                decaying = pts[-1][1] < pts[idx + 1][1] - 0.08
                if earlier_max < tail_level - 0.08 and not (gap_before > 4.0 and decaying):
                    return "insufficient_data", None

    return "no_change", None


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
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        t = [float(x) for x in data.get("timestamps", [])]
        v = [float(x) for x in data.get("values", [])]
        try:
            label, onset = analyze(t, v)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
