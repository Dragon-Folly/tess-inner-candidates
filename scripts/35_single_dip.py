"""Is a single dip on the target star? Pixel regression (pointing, sky and splines fitted together with one transit template), compared with templates placed at control times.
usage: 35_single_dip.py TIC sector tc dur "P:t0:dur,.. other signals" """
import os; os.environ["OMP_NUM_THREADS"] = "2"
import sys, numpy as np, pandas as pd
from transitsearch import io, pixel
tic, s, tc, dur = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); oth = [tuple(map(float, x.split(":"))) for x in sys.argv[5].split(",") if x]; idx = io.load_index("data/catalogs/sector_index.json"); G = pd.read_csv(f"data/gaia/tic{tic}.csv"); G["rp"] = G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag - 0.6); i0 = int(np.argmin(G.rp)); tp = pixel.load_tpf(tic, s, idx, "data/tpf"); prf = pixel.Prf(tp, "data/prf"); x, y = pixel.star_pixels(tp, G); ny, nx = tp["flux"].shape[1:]
for knots in (0.7, 1.0, 1.5):
    R = pixel.PixelRegression(tp, others=oth, knots=knots); oot = R.F.mean(0).reshape(ny, nx); inb = (x > -2) & (x < nx + 1) & (y > -2) & (y < ny + 1) & (G.rp.to_numpy() < G.rp[i0] + 5.5); sc = pixel.fit_scene(oot, prf, x[inb], y[inb]); X, Y = x[i0] + sc["dx"], y[i0] + sc["dy"]; f0 = sc["flux"][np.nonzero(np.nonzero(inb)[0] == i0)[0][0]]; m = prf(X, Y).ravel()
    def amp(D): A = np.c_[m, np.ones(len(m))]; return np.linalg.lstsq(A, D.ravel(), rcond=None)[0][0]/f0*1e6
    D, n, used = R.depth(3000.0, tc, dur, info=True)
    if D is None: print(f"knots {knots}: template not usable (no data on both sides in the same segment)"); continue
    c = [];
    for t in np.arange(R.t.min() + dur, R.t.max() - dur, 0.1):
        if abs(t - tc) < 1.6*dur or any(abs((t - q[1] + q[0]/2) % q[0] - q[0]/2) < 0.75*(q[2] + dur) for q in oth): continue
        E, k = R.depth(3000.0, t, dur)
        if E is not None and k > 0.5*n: c.append(amp(E))
    c = np.array(c); d = amp(D); print(f"S{s} dip at {tc}, {dur*24:.1f} h, knots {knots} d: {d:.0f} ppm on the target; control times: median {np.median(c):+.0f}, scatter {1.4826*np.median(np.abs(c - np.median(c))):.0f} ppm, as deep or deeper {np.mean(c >= d)*100:.1f}% of {len(c)}")
