"""Occultation test at phase 0.5 with the fitted transit shape and local baselines (polynomials marginalised per window), compared with every other orbital phase.
usage: 37_secondary.py {1892|4298}"""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, json, numpy as np
from transitsearch import clean, vet
key = sys.argv[1]; z = np.load(f"results/fit_{key}_prior.npz"); m = json.loads(str(z["meta"])); b, p = m["best"], m["par"]; tic = m["tic"]; P, T0, D = b["P_b"], b["T_b"], p["T14_b_h"][0]/24; dep = p["depth_b_ppm"][0]
d = {k: v for k, v in np.load(f"data/lc_short/tic{tic}.npz").items() if k in ("time", "flux", "sector", "quality")}; oth = [(29.35133, 3202.513, 0.25), (3000, 1364.63, 0.3), (3000, 4269.36, 0.25)] if key == "1892" else [(28.8963, 1398.33255, 0.45), (3000, 2116.48, 0.3), (3000, 4236.9, 0.3)]
out = {}
for deg, half, win in ((2, 0.42, 1.0), (1, 0.30, 1.0), (2, 0.35, 0.75), (3, 0.55, 1.5)):
    lc = clean.prepare(d, binsize=10/1440, window=win, trim=True); t, y, s, sec = lc["t"], lc["raw"], lc["sig"], lc["sector"]; bad = np.abs(vet.phase_offset(t, P, T0)[0]) < 0.62*D
    for q, t0, u in oth: bad |= np.abs(vet.phase_offset(t, q, t0)[0]) < 0.6*u
    t, y, s, sec = t[~bad], y[~bad], s[~bad], sec[~bad]
    def measure(phase, detail=False):
        dt, e = vet.phase_offset(t, P, T0 + phase*P); tr = np.clip((D/2*1.08 - np.abs(dt))/(0.16*D/2), 0, 1); A = B = 0.0; ev = []
        for k in np.unique(e[np.abs(dt) < D/2]):
            i = (e == k) & (np.abs(dt) < half); a = np.abs(dt[i])
            if (a < D/2).sum() < 0.6*D*144 or (dt[i] < -0.6*D).sum() < 6 or (dt[i] > 0.6*D).sum() < 6: continue
            X = np.vander(dt[i]/half, deg + 1)/s[i][:, None]; Q, _ = np.linalg.qr(X); x, r = -tr[i]/s[i], (y[i] - 1)/s[i]; x = x - Q @ (Q.T @ x); r = r - Q @ (Q.T @ r); A += x @ r; B += x @ x; ev.append((int(sec[i][0]), x @ r, x @ x))
        o = (A/B*1e6, B**-0.5*1e6, len(ev)) if B > 0 else (0.0, np.inf, 0); return (o, ev) if detail else o
    (s0, e0, n), ev = measure(0.5, True); ph = np.linspace(D/P*1.2, 1 - D/P*1.2, 1200); ph = ph[np.abs(ph - 0.5) > 1.2*D/P]; g = np.array([measure(x)[:2] for x in ph]); g = g[np.isfinite(g[:, 1])]; sn = g[:, 0]/g[:, 1]; S = sorted({x[0] for x in ev}); bys = {k: (sum(x[1] for x in ev if x[0] == k)/sum(x[2] for x in ev if x[0] == k)*1e6, sum(x[2] for x in ev if x[0] == k)**-0.5*1e6) for k in S}
    print(f"degree {deg}, +-{half} d: phase 0.5 depth {s0:.0f} +- {e0:.0f} ppm ({s0/e0:.1f} sigma, {n} events); other phases: scatter {sn.std():.2f} sigma, as significant {np.mean(sn >= s0/e0)*100:.1f}%, brightenings as strong {np.mean(sn <= -s0/e0)*100:.1f}%; by sector " + " ".join(f"S{k}:{a:.0f}+-{c:.0f}" for k, (a, c) in bys.items())); out[f"deg{deg}_h{half}"] = dict(depth=s0, err=e0, n=n, scatter=float(sn.std()), frac_dip=float(np.mean(sn >= s0/e0)), frac_bright=float(np.mean(sn <= -s0/e0)), by_sector={str(k): v for k, v in bys.items()})
json.dump(out, open(f"results/secondary_{key}.json", "w"), indent=1)
