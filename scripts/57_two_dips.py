"""The two isolated dips of TOI-4298 (BTJD 2116.48 and 4236.90): depth and duration, how unusual they are, whether neighbouring stars dip too, and which periods the data allow if both come from one planet.
usage: 57_two_dips.py [neighbours]      neighbours = also compare with the survey stars within 9 degrees (needs their light curves)      output: results/two_dips.json"""
import json, sys, time, numpy as np, pandas as pd
from transitsearch import clean, vet
TWO = (2116.48, 4236.90); z = np.load("data/lc_short/tic146282666.npz"); d = {k: z[k] for k in ("time", "flux", "sector", "quality")}; B = json.load(open("results/fit_4298_prior.json"))["best"]; Tc = np.array([B[f"Tc{k}"] for k in range(6)]); OUT = {}
def box(t, y, s, c, dur, use, half=0.75, minout=12):          # depth of a box at time c with a local quadratic baseline
    k = (np.abs(t - c) < half) & use; i = np.abs(t[k] - c) < dur/2
    if i.sum() < 0.55*dur*144 or (t[k] < c - dur/2).sum() < minout or (t[k] > c + dur/2).sum() < minout: return None
    x = t[k] - c; A = np.c_[np.ones(k.sum()), x, x**2, i]/s[k][:, None]; b = np.linalg.lstsq(A, y[k]/s[k], rcond=None)[0]; return -b[3]*1e6, 1e6*np.linalg.inv(A.T @ A)[3, 3]**.5
lc = clean.prepare(d, binsize=10/1440, window=1.0, mask=None, trim=False); t, y, s = lc["t"], lc["raw"], lc["sig"]; use = ~((np.abs(vet.phase_offset(t, B["P_b"], B["T_b"])[0]) < 0.125) | (np.min(np.abs(t[:, None] - Tc), 1) < 0.18))
for c0 in TWO:
    q = max(((v[0]/v[1], *v, 24*u, c) for u in np.arange(2, 12.1, 0.5)/24 for c in np.arange(c0 - 0.12, c0 + 0.121, 0.01) for v in [box(t, y, s, c, u, np.ones(len(t), bool))] if v), key=lambda x: x[0]); v8 = box(t, y, s, c0, 8/24, use); OUT[str(c0)] = dict(best_duration_h=q[3], best_centre=q[4], depth=v8[0], err=v8[1]); print(f"dip at {c0}: best duration {q[3]:.1f} h; as an 8-h box {v8[0]:.0f} +- {v8[1]:.0f} ppm ({v8[0]/v8[1]:.1f} sigma)")
G = [(c, *v) for c in np.arange(t.min(), t.max(), 0.05) if min(abs(c - a) for a in TWO) > 0.5 for v in [box(t, y, s, c, 8/24, use)] if v]; G = np.array(G); OUT["elsewhere_max_sigma"] = float((G[:, 1]/G[:, 2]).max()); print(f"the same box at {len(G)} other times: strongest {OUT['elsewhere_max_sigma']:.1f} sigma")
ok = []
for n in range(1, 213):          # one planet: the separation is a whole number of periods, and no other transit may be missing in the data (+-6 h allowed for timing variations)
    P = (TWO[1] - TWO[0])/n; T = TWO[0] + np.arange(-250, 450)*P; T = T[(T > t.min() - 1) & (T < t.max() + 1) & (np.abs(T - TWO[0]) > 1) & (np.abs(T - TWO[1]) > 1)]; bad = False
    for c in T:
        v = [x for x in (box(t, y, s, c + o, 8/24, use) for o in np.arange(-0.25, 0.26, 0.05)) if x]
        if v: b = max(v, key=lambda x: x[0]/x[1]); bad |= b[0] < 329 - 2.5*np.hypot(b[1], 45)
    if not bad: ok.append(round(P, 3))
OUT["allowed_periods"] = ok; print("allowed periods (d):", ok[::-1])
if "neighbours" in sys.argv:
    S = pd.concat([pd.read_csv(f)[["ID", "ra", "dec"]] for f in ("data/catalogs/fgk_sample.csv", "data/catalogs/mdwarf_sample.csv", "data/catalogs/toihost_sample.csv")]).drop_duplicates("ID").set_index("ID"); r, a, b = np.radians, 35.98817, -34.109995; S["sep"] = np.degrees(np.arccos(np.clip(np.sin(r(S.dec))*np.sin(r(b)) + np.cos(r(S.dec))*np.cos(r(b))*np.cos(r(S.ra - a)), -1, 1))); R = {30: [], 106: []}
    for tic in S[(S.sep < 9) & (S.sep > 0.001)].sort_values("sep").index:
        q = None
        for f in ("fgk", "toi", "md"):
            try: q = np.load(f"data/lc_{f}/tic{tic}.npz"); break
            except FileNotFoundError: pass
        if q is None: continue
        for sec, c in zip((30, 106), TWO):
            i = q["sector"] == sec
            if i.sum() < 2000: continue
            m = clean.prepare(dict(time=q["time"][i], flux=q["flux"][i], sector=q["sector"][i], quality=np.zeros(i.sum(), "i4")), binsize=10/1440, window=1.0, mask=None, trim=False); v = box(m["t"], m["raw"], m["sig"], c, 8/24, np.ones(len(m["t"]), bool))
            if v and v[1] < 120: R[sec].append(v)
    OUT["neighbours"] = {str(k): dict(n=len(v), stronger_than_5_sigma=int(sum(x[0]/x[1] > 5 for x in v)), median_ppm=float(np.median([x[0] for x in v]))) for k, v in R.items()}; print("other stars at the same moments:", OUT["neighbours"])
json.dump(OUT, open("results/two_dips.json", "w"), indent=1)
