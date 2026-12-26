"""Did a neighbouring star fade when TESS saw the dips? Gaia DR4 epoch photometry of every star that could cause them.
Gaia resolves the neighbours, so each measurement taken during a predicted dip tests directly whether that star is the source.
usage: 49_gaia_neighbours.py {4298|1892} [b|c]      b = inner signal (default), c = outer one. TOI-4298.01 does not keep a constant period, so for it only the transit that TESS and Gaia saw at the same time is used (Sector 3)
input: data/gaia_dr4/epoch_photometry_ccd_<source_id>.csv (ESA Gaia archive, DataLink product EPOCH_PHOTOMETRY_CCD, Gaia DR4)"""
import sys, json, re, pathlib, numpy as np, pandas as pd, batman
from transitsearch import io, pixel, vet
key, sig = sys.argv[1], (sys.argv[2:] + ["b"])[0]; name = key if sig == "b" else key + sig; z = np.load(f"results/fit_{key}_prior.npz", allow_pickle=True); M = json.loads(str(z["meta"])); tic, best = M["tic"], M["best"]; S = pd.DataFrame(z["samples"], columns=[str(n) for n in z["names"]]); secs = {63698669: [2, 29, 69, 96, 106, 107], 146282666: [3, 30, 104, 105, 106, 107]}[tic]; d0 = 1e-6*M["par"][f"depth_{sig}_ppm"][0]; half = M["par"][f"T14_{sig}_h"][0]/48; TTV = f"P_{sig}" not in best
EPSL_END = 2456890.5 - 2457000   # Gaia's first month (ecliptic-pole scanning, until 21 August 2014) is left out: its photometry is not calibrated as well
# 1. how deep each star would have to eclipse, from its share of the light in the TESS apertures (SPOC PRF at the position of the star)
G = pd.read_csv(f"data/gaia/tic{tic}.csv", dtype={"source_id": str}); G["rp"] = G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag - 0.6); i0 = int(np.argmin(G.rp)); G["sep"] = np.hypot((G.ra - G.ra[i0])*np.cos(np.radians(G.dec[i0])), G.dec - G.dec[i0])*3600; idx = io.load_index("data/catalogs/sector_index.json"); share = []
for s in secs:
    tp = pixel.load_tpf(tic, s, idx, "data/tpf"); prf = pixel.Prf(tp, "data/prf"); x, y = pixel.star_pixels(tp, G); ap = (tp["ap"] & 2) > 0; share.append([10**(-0.4*(r - G.rp[i0]))*prf(a, b)[ap].sum() if np.isfinite(a) else 0 for a, b, r in zip(x, y, G.rp)])
share = np.array(share); ratio = share[:, [i0]]/np.maximum(share, 1e-12); G["need"], G["need_min"] = np.median(ratio, 0)*d0, ratio.min(0)*d0
cand = G[(G.need_min < 1.0) & (G.index != i0)].sort_values("sep"); print(f"TOI-{key}: {len(G)} Gaia stars within {G.sep.max():.0f} arcsec; {len(cand)} could cause the dips with an eclipse of at most 100%")
# 2. shape of the dip: (a) joint-fit model for draws of period, epoch and shape; (b) free of any model, the folded TESS data around the phase of each Gaia measurement
def shape(p, P, grid):
    q = batman.TransitParams(); q.t0, q.per, q.rp, q.ecc, q.w, q.limb_dark = 0.0, P, getattr(p, f"k_{sig}"), 0.0, 90.0, "quadratic"; q.a = (np.exp(p.lnrho)*1000*6.6743e-11*(P*86400)**2/(3*np.pi))**(1/3); q.inc = np.degrees(np.arccos(getattr(p, f"b_{sig}")/q.a)); q.u = [p.u1, p.u2]; return 1 - batman.TransitModel(q, grid).light_curve(q)
grid = np.linspace(-0.3, 0.3, 1201); rng = np.random.default_rng(1); D = S.iloc[rng.choice(len(S), 1500, replace=False)]; Tm = np.array([v for k, v in best.items() if k.startswith("Tc")]) if TTV else None
if TTV: Pd, Td, Pb, Tb = np.full(len(D), 1e5), D.Tc0.to_numpy(), 1e5, Tm[0]      # an endless "period" keeps only the event itself
else: Pd, Td, Pb, Tb = D[f"P_{sig}"].to_numpy(), D[f"T_{sig}"].to_numpy(), best[f"P_{sig}"], best[f"T_{sig}"]
shp = np.array([shape(r, 28.8961 if TTV else P, grid) for r, P in zip(D.itertuples(), Pd)])
tt, yy, ss = z["t"], z["y"] - z["base"], z["s"]; inner = vet.phase_offset(tt, best["P_b"], best["T_b"])[0]
if key == "1892": outer = vet.phase_offset(tt, best["P_c"], best["T_c"])[0]
else: tc = np.array([best[f"Tc{k}"] for k in range(6)]); q = tt[:, None] - tc; outer = q[np.arange(len(q)), np.abs(q).argmin(1)]
ptess, clean = (inner, np.abs(outer) > 0.18) if sig == "b" else (outer, np.abs(inner) > 0.13)
def tess_at(p, w=0.5/24): k = clean & (np.abs(ptess - p) < w); W = 1/ss[k]**2; return -np.sum(W*yy[k])/W.sum(), W.sum()**-0.5
arr = lambda s: np.array([float(x) if x.strip() not in ("", "null", "NaN", "nan", "None") else np.nan for x in re.sub(r"[()\[\]]", "", str(s)).split(",")])
def gaia(sid):
    d = pd.read_csv(f"data/gaia_dr4/epoch_photometry_ccd_{sid}.csv"); f, t, n = [], [], []
    for r in d.itertuples(): a, b = arr(r.af_flux), arr(r.af_obs_time); n.append(np.isfinite(a).sum()); f.append(np.nanmedian(a) if n[-1] else np.nan); t.append(np.nanmean(b) if np.isfinite(b).any() else np.nan)
    f, t, n = map(np.array, (f, t, n)); t = t + 2455197.5; t = t - 1.550519768e-8*(t - 2443144.5003725) - 2457000; ok = (n >= 7) & (t > EPSL_END); return t[ok], f[ok], len(d)      # TCB to TDB; median of the 7-9 chips of one pass
rows, detail = [], {}
for g in cand.itertuples():
    t, f, ntot = gaia(g.source_id); ph = lambda P, T: (t - T + P/2) % P - P/2; p0 = ph(Pb, Tb); out = np.abs(p0) > 1.5*half; f = f/np.median(f[out]); sig = 1.4826*np.median(np.abs(f[out] - 1)); inn = np.abs(p0) < half; nbad = int((np.abs(f[out] - 1) > 5*sig).sum()); eps = (nbad + 1)/(out.sum() + 2)
    lp = lambda r: np.log((1 - eps)*np.exp(-0.5*(r/sig)**2)/sig/np.sqrt(2*np.pi) + eps/0.4*(np.abs(r) < 0.2))      # Gaussian core plus a flat floor for bad readings, whose rate is measured on the same star
    m = np.array([np.interp((t - T + P/2) % P - P/2, grid, s, left=0, right=0) for P, T, s in zip(Pd, Td, shp)])*(g.need/d0); near = m.max(0) > 0; L0 = lp(f[near] - 1).sum(); L1 = lp(f[None, near] - 1 + m[:, near]).sum(1); lnB = np.logaddexp.reduce(L1) - np.log(len(L1)) - L0
    amp = np.linspace(-1, 1.5, 2501); La = np.array([np.logaddexp.reduce(lp(f[None, near] - 1 + a*m[:, near]).sum(1)) for a in amp]); pa = np.exp(La - La.max()); c = np.cumsum(pa)/pa.sum(); q16, q50, q84, up = [amp[np.searchsorted(c, q)] for q in (0.1587, 0.5, 0.8413, 0.99865)]
    T = np.array([tess_at(p) for p in p0[inn]]) if inn.any() else np.zeros((0, 2)); k = g.need/d0; dev = [(k*a - (1 - v))/np.hypot(sig, k*e) for (a, e), v in zip(T, f[inn])]
    rows.append(dict(source_id=g.source_id, sep=round(g.sep, 1), G=round(g.phot_g_mean_mag, 2), eclipse_needed_pct=round(100*g.need, 1), n_gaia=len(f), scatter_pct=round(100*sig, 2), bad=nbad, n_in_dip=int(inn.sum()), events=len(np.unique(np.round((t[inn] - Tb)/Pb))), mean_change_in_dip_pct=round(100*float(np.median(f[inn]) - 1), 2) if inn.any() else np.nan, measured_eclipse_pct=round(100*q50*g.need, 2), err_pct=round(50*(q84 - q16)*g.need, 2), upper_3sigma_pct=round(100*up*g.need, 2), lnB=round(float(lnB), 1), model_free_sigma=round(float(np.sqrt(np.sum(np.square(np.maximum(dev, 0))))), 1) if dev else np.nan))
    detail[g.source_id] = dict(phase_h=(24*p0).round(4).tolist(), t=t.round(5).tolist(), flux=f.round(5).tolist(), need=g.need, scatter=sig, sep=g.sep, G=g.phot_g_mean_mag)
R = pd.DataFrame(rows); pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30); print(R.to_string(index=False)); R.to_csv(f"results/gaia_neighbours_{name}.csv", index=False)
json.dump(dict(tic=tic, half_h=24*half, shape=dict(h=(24*grid[::10]).round(3).tolist(), rel=(np.median(shp, 0)[::10]/d0).round(4).tolist()), stars=detail), open(f"results/gaia_neighbours_{name}.json", "w"))
sid = cand.iloc[0].source_id; q = detail[sid]; o = np.argsort(np.abs(q["phase_h"])); print("nearest star,", sid, "- measurements during the dips:"); [print(f"   BTJD {q['t'][j]:9.3f}  {q['phase_h'][j]:+5.2f} h from mid-dip  brightness {100*q['flux'][j]:6.2f}%   an eclipse would give {100 - 100*q['need']/d0*tess_at(q['phase_h'][j]/24)[0]:5.1f}% (from the folded TESS data, +-{100*q['need']/d0*tess_at(q['phase_h'][j]/24)[1]:.1f})") for j in o if abs(q["phase_h"][j]) < 24*half]
