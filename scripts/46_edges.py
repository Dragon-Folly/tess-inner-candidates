"""Do transits close to data gaps carry the signal? Depth of every transit of the inner signal from the joint fit, split by distance to the nearest gap > 0.3 d (or end of data).
usage: 46_edges.py {1892|4298}"""
import sys, json, importlib.util, numpy as np
sp = importlib.util.spec_from_file_location("figs", "scripts/40_figures.py"); key = sys.argv[1]; sys.argv = [sys.argv[0]]; F40 = importlib.util.module_from_spec(sp); sp.loader.exec_module(F40)
F = F40.Fit(key); d = F40.load(key); g = (d["quality"] == 0) & np.isfinite(d["flux"]); t = np.sort(d["time"][g]); j = np.nonzero(np.diff(t) > 0.3)[0]; edges = np.r_[t[0], t[j], t[j + 1], t[-1]]; y, s = F.y - F.mc, F.s*F.jit; k2 = F.b["k_b"]**2*1e6; n0 = np.round((t[0] - F.Tb)/F.Pb) - 1; R = []
for n in np.arange(n0, n0 + 400):
    tc = F.Tb + n*F.Pb; q = (F.eb == np.round((tc - F.Tb)/F.Pb)) & (np.abs(F.db) < 0.3); w = 1/s[q]**2 if q.any() else np.zeros(0)
    if not q.any() or np.sum(F.mb[q]**2) == 0: continue
    x = np.sum(w*F.mb[q]**2); full = np.sum(np.abs(F.db[q]) < F.Db/48)*10/60/F.Db; R.append((tc, np.sum(w*y[q]*F.mb[q])/x*k2, x**-0.5*k2, np.abs(edges - tc).min(), full))
R = np.array(R); print("  mid-transit  depth  error  days to gap  coverage"); [print(f"  {a:10.3f} {b:6.0f} {c:6.0f} {e:8.2f} {f:8.2f}") for a, b, c, e, f in R]
def mean(m): w = 1/R[m, 2]**2; return float((w*R[m, 1]).sum()/w.sum()), float(w.sum()**-0.5), int(m.sum())
O = dict(all=mean(R[:, 3] > -1)); w = 1/R[:, 2]**2; O["chi2"] = [float((w*(R[:, 1] - O["all"][0])**2).sum()), len(R) - 1]
for lim in (0.5, 0.75, 1.0, 1.5): O[f"near_{lim}"] = mean(R[:, 3] <= lim) if (R[:, 3] <= lim).any() else None; O[f"far_{lim}"] = mean(R[:, 3] > lim)
print({k: (np.round(v, 1).tolist() if v else v) for k, v in O.items()}); O["transits"] = R.tolist(); json.dump(O, open(f"results/edges_{key}.json", "w"), indent=1)
