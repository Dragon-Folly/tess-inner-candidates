"""Individual mid-transit times of TOI-4298.01 and TOI-1892.02 with the joint-fit transit shape, for several baselines and for SAP as well as PDCSAP flux; test of a linear ephemeris.
usage: 43_transit_times.py {4298|1892}"""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, json, numpy as np
from transitsearch import clean, vet, fit
key = sys.argv[1]; z = np.load(f"results/fit_{key}_prior.npz"); m = json.loads(str(z["meta"])); b, p = m["best"], m["par"]; tic = m["tic"]; C = {"4298": (28.8963, [1398.406, 2120.671, 4201.293, 4230.163, 4259.071, 4287.963], [2116.48, 4236.90]), "1892": (29.35133, [3202.513, 4259.162, 4288.513], [1364.63, 4269.36])}[key]
P, TT, EX = C; rho = float(np.exp(b["lnrho"])); d0 = np.load(f"data/lc_short/tic{tic}.npz"); U = (b["u1"], b["u2"]); D = p["T14_c_h"][0]/24; R = {}
for name in ("flux", "sap"):
    if name not in d0.files: print("no column", name, d0.files); continue
    for deg, half in ((1, 0.55), (2, 0.55), (2, 0.8), (3, 0.8)):
        lc = clean.prepare(dict(time=d0["time"], flux=d0[name], sector=d0["sector"], quality=d0["quality"]), binsize=10/1440, window=1.0, trim=True); t, y, s = lc["t"], lc["raw"], lc["sig"]; bad = np.abs(vet.phase_offset(t, b["P_b"], b["T_b"])[0]) < 0.0
        for e in EX: bad |= np.abs(t - e) < 0.14
        yb = y - (fit.model(t, b["P_b"], b["T_b"], b["k_b"], b["b_b"], rho, U) - 1); o = []
        for tc in TT:
            i = (np.abs(t - tc) < half) & ~bad; x = t[i] - tc; X = np.vander(x/half, deg + 1)/s[i][:, None]; Q, _ = np.linalg.qr(X); r0 = (yb[i] - 1)/s[i]; g = np.arange(-0.25, 0.2501, 0.002); c = []
            for dt in g: r = r0 - (fit.model(t[i], P, tc + dt, b["k_c"], b["b_c"], rho, U) - 1)/s[i]; r = r - Q @ (Q.T @ r); c.append(r @ r)
            c = np.array(c); w = np.exp(-0.5*(c - c.min())); w /= w.sum(); mu = (w*g).sum(); o.append((tc + mu, np.sqrt((w*(g - mu)**2).sum()), int(i.sum())))
        R[f"{name} deg{deg} half{half}"] = o
E = np.round((np.array(TT) - TT[0])/P); 
for k, o in R.items():
    T, e = np.array([x[0] for x in o]), np.array([x[1] for x in o]); A = np.vander(E, 2)/e[:, None]; q, *_ = np.linalg.lstsq(A, T/e, rcond=None); res = T - np.polyval(q, E); line = f"{k:18s} " + " ".join(f"{a:.3f}+-{c:.3f}" for a, c in zip(T, e)) + f" | linear: P={q[0]:.5f}, residuals (min) {np.round(res*1440).astype(int).tolist()}, chi2 {np.sum((res/e)**2):.1f}/{len(T)-2}"
    if key == "4298": j = np.arange(6) != 1; q2, *_ = np.linalg.lstsq(A[j], (T/e)[j], rcond=None); r2 = T - np.polyval(q2, E); line += f" | without S30: P={q2[0]:.5f}, chi2 {np.sum((r2/e)[j]**2):.1f}/3, S30 is {r2[1]*1440:.0f} min off"
    print(line)
json.dump({k: v for k, v in R.items()}, open(f"results/transit_times_{key}.json", "w"), indent=1)
