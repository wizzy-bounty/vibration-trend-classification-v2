import os, json, math
def md(a):
    s = sorted(a); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2
def fit(x, y):
    mx = sum(x) / len(x); my = sum(y) / len(y)
    xx = sum((a - mx) ** 2 for a in x)
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / xx if xx else 0.0
def solve(t, v):
    n = len(t); lv = sorted(math.log(x) for x in v)
    ps = [0.0]; ps2 = [0.0]
    for x in lv: ps.append(ps[-1] + x); ps2.append(ps2[-1] + x * x)
    bv = None
    for i in range(2, n - 1):
        if i > 0.6 * n: break
        m1 = ps[i] / i; m2 = (ps[n] - ps[i]) / (n - i)
        var = ps2[i] - i * m1 * m1 + ps2[n] - ps2[i] - (n - i) * m2 * m2
        if bv is None or var < bv[0]: bv = (var, i, m1, m2)
    thr = None
    if bv and bv[3] - bv[2] >= 0.79 and math.exp(bv[2]) < 0.25:
        cut = (lv[bv[1] - 1] + lv[bv[1]]) / 2
        lo = [t[i] for i in range(n) if math.log(v[i]) <= cut]
        up = [t[i] for i in range(n) if math.log(v[i]) > cut]
        reach = (max(lo) - t[0]) / (t[-1] - t[0]) if lo and t[-1] > t[0] else 0
        if reach >= 0.65 or (up and lo and min(up) < max(lo)) or len(lo) <= 0.2 * n: thr = math.exp(cut)
    A = [(t[i], v[i]) for i in range(n) if thr is None or v[i] > thr]
    if len(A) < 15 or A[-1][0] - A[0][0] < 14: return "insufficient_data", None
    at = [a[0] for a in A]; av = [math.log(a[1]) for a in A]; kp = [True] * len(A)
    for i in range(1, len(A) - 1):
        d1 = av[i] - av[i - 1]; d2 = av[i] - av[i + 1]
        if d1 * d2 > 0 and abs(d1) > 0.8 and abs(d2) > 0.8: kp[i] = False
    T = [at[i] for i in range(len(A)) if kp[i]]; Y = [av[i] for i in range(len(A)) if kp[i]]
    m = len(T); B = 45; wdt = (T[-1] - T[0]) / B; bins = [[] for _ in range(B)]
    for i in range(m): bins[min(B - 1, int((T[i] - T[0]) / wdt) if wdt else 0)].append(Y[i])
    bx = []; by = []
    for b in range(B):
        if bins[b]:
            s = sorted(bins[b]); bx.append(T[0] + (b + 0.5) * wdt); by.append(s[min(len(s) - 1, int(0.6 * len(s)))])
    nb = len(by); dif = [abs(by[i + 1] - by[i]) for i in range(nb - 1)]
    sig = 1.4826 * md(dif) / math.sqrt(2) if dif else 0.05
    TT = min(0.4, max(0.14, 3.0 * sig)); DL = max(0.16, 2.2 * sig)
    P = [0.0]; P2 = [0.0]
    for y in by: P.append(P[-1] + y); P2.append(P2[-1] + y * y)
    def seg(i, j):
        c = j - i; mu = (P[j] - P[i]) / c
        return P2[j] - P2[i] - c * mu * mu, mu
    s0, _ = seg(0, nb); bs = (1e18, None, 0, 0)
    for k in range(2, nb - 1):
        if bx[k] - bx[0] < 8 or bx[-1] - bx[k] < 10: continue
        s1, a = seg(0, k); s2, b = seg(k, nb)
        if s1 + s2 < bs[0]: bs = (s1 + s2, k, a, b)
    bp = (1e18, None, None, 0, 0, 0)
    for k1 in range(2, nb - 2):
        if bx[k1] - bx[0] < 8: continue
        s1, a = seg(0, k1)
        for k2 in range(k1 + 1, nb - 1):
            if bx[-1] - bx[k2] < 5: continue
            s2, b = seg(k1, k2); s3, c = seg(k2, nb)
            if b > a and s1 + s2 + s3 < bp[0]: bp = (s1 + s2 + s3, k1, k2, a, b, c)
    def ot(bt):
        for i in range(m):
            if T[i] >= bt: return (T[i - 1] + T[i]) / 2 if i else T[i]
        return T[-1]
    def cf(bt):
        pre = [x for x in T if x < bt]; post = [x for x in T if x >= bt]
        return len(pre) >= 6 and len(post) >= 7 and pre[-1] - pre[0] >= 10 and post[-1] - post[0] >= 14
    def rf(pre):
        for i in range(2, nb):
            if by[i] > pre + DL and md(by[i:i + 3]) > pre + 0.8 * DL: return bx[i] - wdt / 2, i
        return None, None
    if bp[1] is not None:
        sp, k1, k2, a, b, c = bp
        if b - a > TT and c - a < 0.5 * (b - a) and sp < bs[0] * 0.9 and sp < s0 * 0.8:
            bt = bx[k1] - wdt / 2; rb, ri = rf(a)
            if rb is not None and cf(rb): bt = rb
            if cf(bt): return "spike_recovery", ot(bt)
    ss, ks, sa, sb = bs
    if ks is not None and sb - sa > TT and ss < s0 * 0.75:
        bt = bx[ks] - wdt / 2
        if cf(bt):
            rb, ri = rf(sa)
            if rb is not None and cf(rb): bt = rb
            post = by[ri:] if ri else by[ks:]; np_ = len(post)
            q1 = md(post[:max(1, np_ // 4)]); q3 = md(post[np_ // 2:max(3, 3 * np_ // 4)]); q4 = md(post[-max(1, np_ // 4):])
            if q4 - q3 > 0.35 * TT and q4 - q1 > TT:
                sl = fit(bx[ri:ri + 8], by[ri:ri + 8]) if ri else 0
                return "sustained_rise", ot(max(T[0], bt - DL / sl if sl > 0.005 else bt))
            return "step_stable", ot(bt)
    b0 = md(Y[:max(5, m // 5)]); j = m - 1
    while j >= 0 and Y[j] > b0 + TT: j -= 1
    if 2 <= m - 1 - j <= 5 and j >= 0 and T[-1] - (T[j] + T[j + 1]) / 2 < 7: return "insufficient_data", None
    return "no_change", None
def write_entry(do, f, lab, on):
    with open(os.path.join(do, f[:-3] + ".out"), "w", encoding="utf-8") as fh: fh.write(json.dumps({"label": lab, "onset_time": on}) + "\n")
def main():
    di = os.environ.get("MAKEFUN_INPUT_DIR", "/input"); do = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(do, exist_ok=True)
    for f in sorted(os.listdir(di)):
        if not f.endswith(".in"): continue
        with open(os.path.join(di, f), encoding="utf-8") as fh: d = json.load(fh)
        lab, on = solve(d["timestamps"], d["values"])
        write_entry(do, f, lab, on)
if __name__ == "__main__": main()
