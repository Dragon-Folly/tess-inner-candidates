"""Write the inputs of the TRICERATOPS runs (folded light curve with the fitted baselines removed, photometric apertures) for the separate environment.
usage: 32a_fpp_input.py {1892|4298}"""
import sys, json, numpy as np, pandas as pd, pathlib
from transitsearch import io, pixel, vet
key = sys.argv[1]; z = np.load(f"results/fit_{key}_prior.npz"); m = json.loads(str(z["meta"])); tic = m["tic"]; p = m["par"]; idx = io.load_index("data/catalogs/sector_index.json"); secs = {63698669: [2, 29, 69, 96, 106, 107], 146282666: [3, 30, 104, 105, 106, 107]}[tic]; aps = []
for s in secs: tp = pixel.load_tpf(tic, s, idx, "data/tpf"); iy, ix = np.nonzero(tp["ap"] & 2); aps.append(np.c_[ix + tp["col0"], iy + tp["row0"]].tolist())
t, y, s = z["t"], 1 + z["y"] - z["base"], z["s"]; best = m["best"]; out = dict(tic=tic, sectors=secs, aps=aps)
def off(P, T0):          # time from the nearest transit; T0 may be a list of measured times (TOI-4298.01)
    if np.ndim(T0) == 0: return vet.phase_offset(t, P, T0)[0]
    d = t[:, None] - np.array(T0); return d[np.arange(len(t)), np.abs(d).argmin(1)]
def fold(P, T0, dur, other):
    dt = off(P, T0); o = np.abs(off(*other[:2])) < 0.6*other[2]; g = (np.abs(dt) < 2.5*dur) & ~o; x, f, e = dt[g], y[g], s[g]; b = np.floor((x + 2.5*dur)/(dur/16)).astype(int); u = np.unique(b); w = 1/e**2; X = [np.sum((x*w)[b == k])/np.sum(w[b == k]) for k in u]; F = [np.sum((f*w)[b == k])/np.sum(w[b == k]) for k in u]; E = [np.sum(w[b == k])**-0.5 for k in u]; return dict(time=X, flux=F, err=float(np.median(E)), n=int(g.sum()))
Tb, Pb = best["T_b"], best["P_b"]; Db = p["T14_b_h"][0]/24; Dc = p["T14_c_h"][0]/24
c = (best["P_c"], best["T_c"], Dc) if "P_c" in best else (28.8961, [best[f"Tc{k}"] for k in range(6)], Dc); out["b"] = dict(P=Pb, dur=Db, depth=best["k_b"]**2, Rp=p["Rp_b"][0], **fold(Pb, Tb, Db, c))
out["c"] = dict(P=c[0], dur=Dc, depth=best["k_c"]**2, Rp=p["Rp_c"][0], **fold(c[0], c[1], Dc, (Pb, Tb, Db)))
json.dump(out, open(f"data/target/fpp_input_{key}.json", "w")); print({k: (out[k]["P"], out[k]["dur"]*24, out[k]["depth"]*1e6, out[k]["err"]*1e6, len(out[k]["time"])) for k in ("b", "c") if k in out}, [len(a) for a in aps])
