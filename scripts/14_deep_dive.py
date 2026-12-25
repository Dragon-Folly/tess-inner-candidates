"""Deep vetting of one signal with the full SPOC products (PDCSAP, SAP, background, centroids, quality flags).
usage: 14_deep_dive.py TIC P t0 dur [known P:t0:dur,...]"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, pathlib, numpy as np, pandas as pd
from transitsearch import io, clean, vet
tic, P0, T0, D0 = int(sys.argv[1]), *map(float, sys.argv[2:5]); known = [tuple(map(float, x.split(":"))) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 and sys.argv[5] else []
CAT, OUT = pathlib.Path("data/catalogs"), pathlib.Path("data/lc_short"); idx = io.load_index(CAT/"sector_index.json"); S = pd.read_csv(os.environ.get("SAMPLE", CAT/"mdwarf_sample.csv")).set_index("ID"); st = S.loc[tic]
io.download_star(tic, [int(x) for x in str(st.sectors).split()], idx, OUT); d, meta = io.load_star(tic, OUT); rho = float(st.rho_s)
print(f"TIC {tic} Tmag {st.Tmag:.2f} Teff {st.Teff:.0f} R {st.R:.3f} rho/sun {rho:.1f}"); print("  sector cam ccd crowdsap flfrcsap cdpp1h:", " | ".join(f"S{m['sector']} {m['camera']}.{m['ccd']} {m['CROWDSAP']:.3f} {m['FLFRCSAP']:.2f} {m['CDPP1_0']:.0f}" for m in meta))
def intr(x, sig, pad=0.015):
    m = np.zeros(len(x), bool)
    for p, t, u in sig: m |= np.abs(vet.phase_offset(x, p, t)[0]) < 0.75*u + pad
    return m
print("\n[1] detrending window / bin size (known signals and this one masked while detrending)")
GRID = ((10, 0.6), (10, 0.75), (10, 1.0), (10, 1.5), (20, 0.75), (6, 0.75)) if os.environ.get("FGK") else ((6, 0.3), (6, 0.4), (6, 0.6), (6, 1.0), (10, 0.5), (4, 0.4)); REF = GRID[1]
for b, w in GRID:
    lc = clean.prepare(d, binsize=b/1440, window=w, mask=lambda x: intr(x, known + [(P0, T0, D0)]), trim=True); keep = ~intr(lc["t"], known); v = vet.vet(lc, rho, vet.refine(lc, rho, P0, keep=keep), keep=keep)
    print(f"  bin {b:2d} min win {w:.1f} d: P={v['period']:.6f} t0={v['t0']:.4f} dep={v['depth']*1e6:5.0f} dur={v['dur']*24:.2f} h S/N={v['snr_pink']:5.2f} (beta {v['beta']:.2f}, fred {v['ms_fred']:.2f}) n={v['n_tr']} jk={v['snr_wo_best']:.1f} odd/even {v['odd']*1e6:.0f}/{v['even']*1e6:.0f} ({v['odd_even_sigma']:.1f}s) sec {v['sec05_sigma']:.1f}s ter {v['ms_ter']:.1f} pos {v['ms_pos']:.1f} chi2p {v['chi2_p']:.2f}")
    if (b, w) == REF: V, LC, K = v, lc, keep
P, t0, dur = V["period"], V["t0"], V["dur"]; n1 = (LC["t"].max() - t0)/P
print("\n[2] depth by sector"); ev = vet.events(LC["t"][K], LC["f"][K], LC["sig"][K], P, t0, dur, LC["binsize"], V["beta"]); se = LC["sector"][np.clip(np.searchsorted(LC["t"], ev["tc"]), 0, len(LC["t"]) - 1)]; w = 1/ev["err"]**2
for s in np.unique(se): m = se == s; dd, ee = np.sum((w*ev["depth"])[m])/w[m].sum(), w[m].sum()**-0.5; print(f"  S{s}: {dd*1e6:6.0f} +- {ee*1e6:4.0f} ppm ({dd/ee:4.1f}s, {m.sum()} transits, S/N of single events {np.round(ev['depth'][m]/ev['err'][m], 1).tolist()[:16]})")
print("\n[3] cadence flags near transits: fraction of transit windows within 0.1 d of a momentum dump (bit 32) vs whole-orbit average")
t, q = d["time"], d["quality"]; dump = t[(q & 32) > 0]; print(f"  dumps: {len(dump)} cadences;", end=" ")
if len(dump):
    e = np.array([np.min(np.abs(dump - x)) for x in ev["tc"]]); g = np.random.default_rng(1).uniform(0, P, 400); r = []
    for z in g: tt = ev["tc"] + z; r.append(np.mean([np.min(np.abs(dump - x)) < 0.1 for x in tt]))
    print(f"transits {np.mean(e < 0.1):.2f}, random phases {np.mean(r):.2f} +- {np.std(r):.2f}; nearest dump to a transit {e.min():.2f} d")
    for mis in (np.diff(np.unique(np.round(dump, 1))),): u = mis[mis > 0.5]; print(f"  typical dump spacing {np.median(u):.2f} d" if len(u) else "")
print("\n[4] other time series folded on the same ephemeris (in-transit minus out-of-transit)")
good = (q == 0) & np.isfinite(d["flux"]) & np.isfinite(d["sap"])
def folded(y, name, unit, scale=1.0, frac=True):
    D, E = [], []
    for s in np.unique(d["sector"]):
        i = good & (d["sector"] == s) & np.isfinite(y); tt, yy = t[i], y[i].astype("f8"); yy = yy/np.median(yy) if frac else yy
        a, e = vet.phase_offset(tt, P, t0); kn = intr(tt, known)
        for ep in np.unique(e[np.abs(a) < dur/2]):
            j = (e == ep) & ~kn; ii = j & (np.abs(a) < dur/2); oo = j & (np.abs(a) > 0.7*dur) & (np.abs(a) < 2.2*dur)
            if ii.sum() < 5 or (oo & (a < 0)).sum() < 5 or (oo & (a > 0)).sum() < 5: continue
            c = np.polyfit(a[oo], yy[oo], 1); rr = yy[oo] - np.polyval(c, a[oo]); D.append(np.mean(yy[ii] - np.polyval(c, a[ii]))); E.append(clean.mad_std(rr)*np.sqrt(1/ii.sum() + 1/oo.sum()))
    D, E = np.array(D), np.array(E); W = 1/E**2; m = np.sum(W*D)/W.sum(); er = W.sum()**-0.5; z = D/E; em = max(1, clean.mad_std((D - m)/E)); print(f"  {name:22s}: {m*scale:9.2f} +- {er*em*scale:6.2f} {unit} ({m/er/em:5.1f}s, n={len(D)})"); return m, er*em
folded(d["flux"], "PDCSAP flux", "ppm", 1e6); folded(d["sap"], "SAP flux", "ppm", 1e6); folded(d["bkg"], "background", "ppm", 1e6)
folded(d["ccol"] - d["pcol"], "centroid column", "mpix", 1e3, False); folded(d["crow"] - d["prow"], "centroid row", "mpix", 1e3, False); folded(d["pcol"], "pointing column", "mpix", 1e3, False); folded(d["prow"], "pointing row", "mpix", 1e3, False)
json.dump({k: v for k, v in V.items()}, open(f"results/deep_{tic}_{P0:.3f}.json", "w"), default=float, indent=1)
print(f"\nadopted: P={P:.7f} t0={t0:.5f} (BTJD) next-epoch count {n1:.0f}, dur {dur*24:.2f} h, expected max {clean.tdur_max(P, rho)*24:.2f} h; P/13.7={P/13.7:.3f}, 13.7/P={13.7/P:.3f}")
