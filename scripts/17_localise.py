"""Where on the sky is the signal? Joint PRF localisation over all sectors + chi^2 of every Gaia neighbour.
usage: 17_localise.py TIC P t0 dur "s1 s2 .." [veto P:t0:dur,...]"""
import os; os.environ["OMP_NUM_THREADS"] = "2"
import sys, pathlib, numpy as np, pandas as pd
from transitsearch import io, pixel
tic, P, t0, dur = int(sys.argv[1]), *map(float, sys.argv[2:5]); secs = [int(s) for s in sys.argv[5].split()]; veto = [tuple(map(float, x.split(":"))) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 and sys.argv[6] else None
idx = io.load_index("data/catalogs/sector_index.json"); G = pd.read_csv(f"data/gaia/tic{tic}.csv"); G["rp"] = G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag - 0.6); tgt = {117799904: 3174921811836948864, 165827520: 6163541785049288960}.get(tic) or G.source_id[np.argmin(G.rp)]
i0 = int(np.nonzero(G.source_id == tgt)[0][0]); print("target Gaia DR3", tgt, "G", round(G.phot_g_mean_mag[i0], 2)); half, st = 2.0, 0.1; off = np.arange(-half, half + 1e-6, st); joint = np.zeros((len(off), len(off))); tab = np.zeros((len(G), len(secs))); amp = np.zeros((len(G), len(secs))); aer = np.zeros_like(amp); save = {}; ntr = []
xi = None
for k, s in enumerate(secs):
    tp = pixel.load_tpf(tic, s, idx, "data/tpf"); prf = pixel.Prf(tp, "data/prf"); x, y = pixel.star_pixels(tp, G); ny, nx = tp["flux"].shape[1:]
    I = pixel.difference_image(tp, P, t0, dur, veto=veto); ntr.append(I["n"]); inb = (x > -2) & (x < nx + 1) & (y > -2) & (y < ny + 1) & (G.rp.to_numpy() < G.rp[i0] + 5.5); sc = pixel.fit_scene(I["oot"], prf, x[inb], y[inb])
    # empirical per-pixel noise from difference images at 60 control phases away from the transit and from phase 0.5
    ctl = [pixel.difference_image(tp, P, t0 + f*P, dur, veto=veto) for f in np.r_[np.linspace(0.1, 0.4, 30), np.linspace(0.6, 0.9, 30)]]; ctl = np.array([c["diff"] for c in ctl if c is not None]); emp = 1.4826*np.median(np.abs(ctl - np.median(ctl, 0)), 0); E = np.maximum(emp, I["err"])
    X, Y = x + sc["dx"], y + sc["dy"]; r, n = pixel.fit_sources(I["diff"], E, prf, [(X[i0], Y[i0])]); f0 = sc["flux"][np.nonzero(np.nonzero(inb)[0] == i0)[0][0]]
    # sky grid in units of pixels but oriented along East/North so that sectors can be added
    c = np.cos(np.radians(G.dec[i0])); w = tp["wcs"]; e1 = np.array(w.all_world2pix(G.ra[i0] + 21/3600/c, G.dec[i0], 0)) - np.array(w.all_world2pix(G.ra[i0], G.dec[i0], 0)); n1 = np.array(w.all_world2pix(G.ra[i0], G.dec[i0] + 21/3600, 0)) - np.array(w.all_world2pix(G.ra[i0], G.dec[i0], 0))
    pts = [(X[i0] + a*e1[0] + b*n1[0], Y[i0] + a*e1[1] + b*n1[1]) for b in off for a in off]; m, _ = pixel.fit_sources(I["diff"], E, prf, pts); chi = np.where(m[:, 1] > 0, m[:, 0], np.nanmax(m[:, 0])).reshape(len(off), len(off)); joint += chi
    def cen(c2): p = np.exp(-0.5*(c2 - c2.min())); p /= p.sum(); A, B = np.meshgrid(off, off); ma, mb = (p*A).sum(), (p*B).sum(); return ma*21, mb*21, np.sqrt((p*(A - ma)**2).sum())*21, np.sqrt((p*(B - mb)**2).sum())*21
    q = cen(chi); print(f"S{s}: {I['n']} transits; WCS->PRF offset ({sc['dx']:+.2f},{sc['dy']:+.2f}) px; target flux {f0:.0f} e/s; diff amplitude at target {r[0,1]:.2f}+-{r[0,2]:.2f} e/s = {r[0,1]/f0*1e6:.0f}+-{r[0,2]/f0*1e6:.0f} ppm of target ({r[0,1]/r[0,2]:.1f}s); chi2 {r[0,0]:.0f}/{n-2}; source offset E {q[0]:+.1f}+-{q[2]:.1f}\" N {q[1]:+.1f}+-{q[3]:.1f}\"")
    u, _ = pixel.fit_sources(I["diff"], E, prf, list(zip(X, Y))); tab[:, k], amp[:, k], aer[:, k] = u[:, 0], u[:, 1], u[:, 2]; save[f"s{s}"] = dict(diff=I["diff"], err=E, oot=I["oot"], x=X, y=Y, ap=tp["ap"], f0=f0, scene=sc["model"], e1=e1, n1=n1)
q = cen(joint); print(f"\nJOINT: source offset E {q[0]:+.2f}+-{q[2]:.2f}\" N {q[1]:+.2f}+-{q[3]:.2f}\"  -> {np.hypot(q[0], q[1]):.2f}\" = {np.sqrt((q[0]/q[2])**2 + (q[1]/q[3])**2):.1f} sigma from the target; chi2 at target - minimum = {tab[i0].sum() - joint.min():.1f}")
G["sep"] = np.hypot((G.ra - G.ra[i0])*np.cos(np.radians(G.dec[i0])), G.dec - G.dec[i0])*3600; G["dchi2"] = tab.sum(1) - tab[i0].sum(); W = 1/aer**2; G["amp"] = np.sum(W*amp, 1)/W.sum(1); G["need"] = np.where(G.amp > 0, amp[i0].mean()/np.array([save[f's{s}']['f0'] for s in secs]).mean()*10**(0.4*(G.rp - G.rp[i0])), np.nan)
print("neighbours (dchi2 = how much worse than the target hypothesis; 'need' = eclipse depth required on that star to mimic the signal if all its light were captured)"); print(G[(G.sep < 90) & (G.need < 1.5)].sort_values("dchi2")[["source_id", "sep", "phot_g_mean_mag", "rp", "dchi2", "need"]].head(14).to_string(index=False))
np.savez_compressed(f"results/pixel_{tic}_{P:.3f}.npz", joint=joint, off=off, secs=secs, src=G.source_id.to_numpy(), rp=G.rp.to_numpy(), i0=i0, dchi2=G.dchi2.to_numpy(), sep=G.sep.to_numpy(), offset=np.array(q), ntr=ntr, **{f"{k}_{a}": b for k, v in save.items() for a, b in v.items()})
