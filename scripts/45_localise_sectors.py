"""Sector-by-sector check of the localisation: how often do difference images at control phases show a feature as strong, and as far from the target, as the real one?
usage: 45_localise_sectors.py TIC P t0 dur "s1 s2 .." "P:t0:dur,.. (other signals)" """
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, json, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import io, pixel
tic, P, t0, dur = int(sys.argv[1]), *map(float, sys.argv[2:5]); secs = [int(s) for s in sys.argv[5].split()]; oth = [tuple(map(float, x.split(":"))) for x in sys.argv[6].split(",") if x]
def chi(D, err, M):
    w = 1/err.ravel()**2; y = D.ravel(); S = w.sum(); yb = (w*y).sum()/S; mb = M @ w/S; yy = (w*(y - yb)**2).sum(); my = M @ (w*y) - mb*(w*y).sum(); mm = (M**2) @ w - mb**2*S; a = my/mm; return np.where(a > 0, yy - my**2/mm, yy), yy
def one(s):
    idx = io.load_index("data/catalogs/sector_index.json"); G = pd.read_csv(f"data/gaia/tic{tic}.csv"); G["rp"] = G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag - 0.6); i0 = int(np.argmin(G.rp)); z = np.load(f"results/loc2_{tic}_{P:.3f}.npz", allow_pickle=True); off = z["off"]; XX, YY = np.meshgrid(off*21, off*21)
    tp = pixel.load_tpf(tic, s, idx, "data/tpf"); prf = pixel.Prf(tp, "data/prf"); R = pixel.PixelRegression(tp, others=oth, knots=1.0); X, Y, e1, n1, err, f0 = (z[f"s{s}_{k}"] for k in ("X", "Y", "e1", "n1", "err", "f0"))
    M = np.array([prf(X[i0] + a*e1[0] + b*n1[0], Y[i0] + a*e1[1] + b*n1[1]).ravel() for b in off for a in off]); T = prf(X[i0], Y[i0]).ravel(); D, n = R.depth(P, t0, dur)
    ph = [f for f in np.arange(0.04, 0.965, 0.0125) if abs(f*P) > 1.3*dur and abs((1 - f)*P) > 1.3*dur]; C = [R.depth(P, t0 + f*P, dur) for f in ph]; A = np.array([d*np.sqrt(m/n) for d, m in C if d is not None and m > 0.4*n]); A -= np.median(A, 0)
    def stat(im): g, yy = chi(im, err, M); j = int(np.argmin(g)); return yy - g[j], chi(im, err, T[None])[0][0] - g[j], float(np.hypot(XX.ravel()[j], YY.ravel()[j]))
    o = stat(D); amp = 278e-6 if tic == 63698669 else 250e-6; noise = np.array([stat(a) for a in A]); inj = np.array([stat(a + amp*float(f0)*T.reshape(D.shape)) for a in A])
    return dict(sector=s, n_control=len(A), improvement=o[0], target_minus_best=o[1], offset_arcsec=o[2], noise_improvement_ge=float((noise[:, 0] >= o[0]).mean()), injected_target_minus_best_ge=float((inj[:, 1] >= o[1]).mean()), injected_target_minus_best_90=float(np.percentile(inj[:, 1], 90)), noise_improvement_90=float(np.percentile(noise[:, 0], 90)))
if __name__ == "__main__":
    with mp.get_context("spawn").Pool(3) as p: O = p.map(one, secs)
    for o in O: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items()})
    json.dump(O, open(f"results/loc_sectors_{tic}.json", "w"), indent=1)
