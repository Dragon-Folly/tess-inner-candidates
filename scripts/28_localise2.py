"""PRF localisation from pixel-level regression (pointing, sky and splines fitted together with the transit).
usage: 28_localise2.py TIC P t0 dur "s1 s2 .." "P:t0:dur,.. (other signals, modelled)" [inject]"""
import os; os.environ["OMP_NUM_THREADS"] = "2"
import sys, json, pathlib, numpy as np, pandas as pd
from transitsearch import io, pixel
tic, P, t0, dur = int(sys.argv[1]), *map(float, sys.argv[2:5]); secs = [int(s) for s in sys.argv[5].split()]; oth = [tuple(map(float, x.split(":"))) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 and sys.argv[6] else []; INJ = len(sys.argv) > 7
idx = io.load_index("data/catalogs/sector_index.json"); G = pd.read_csv(f"data/gaia/tic{tic}.csv"); G["rp"] = G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag - 0.6); i0 = int(np.argmin(G.rp)); half, st = 1.5, 0.05; off = np.arange(-half, half + 1e-6, st); SEC = []; KNOTS = float(os.environ.get('KNOTS', 1.0))
c0 = np.cos(np.radians(G.dec[i0])); G["sep"] = np.hypot((G.ra - G.ra[i0])*c0, G.dec - G.dec[i0])*3600; near = np.nonzero((G.sep < 90).to_numpy() & (G.rp < G.rp[i0] + 9).to_numpy())[0]
for s in secs:
    tp = pixel.load_tpf(tic, s, idx, "data/tpf"); prf = pixel.Prf(tp, "data/prf"); x, y = pixel.star_pixels(tp, G); ny, nx = tp["flux"].shape[1:]; inb = (x > -2) & (x < nx + 1) & (y > -2) & (y < ny + 1) & (G.rp.to_numpy() < G.rp[i0] + 5.5); R = pixel.PixelRegression(tp, others=oth, knots=KNOTS); oot = R.F.mean(0).reshape(ny, nx); sc = pixel.fit_scene(oot, prf, x[inb], y[inb]); X, Y = x + sc["dx"], y + sc["dy"]; f0 = sc["flux"][np.nonzero(np.nonzero(inb)[0] == i0)[0][0]]
    D, n, used = R.depth(P, t0, dur, info=True)
    if D is None: print(f"S{s}: no usable transit"); continue
    ph = [f for f in np.arange(0.04, 0.965, 0.0125) if abs(f*P) > 1.3*dur and abs((1 - f)*P) > 1.3*dur]; C = [(R.depth(P, t0 + f*P, dur), f) for f in ph]; C = [(d*np.sqrt(m/n), f, m) for (d, m), f in C if d is not None and m > 0.4*n]; A = np.array([c[0] for c in C]); A = A - np.median(A, 0)
    err = 1.4826*np.median(np.abs(A), 0); err = np.maximum(err, 0.3*np.median(err)); w = tp["wcs"]; e1 = np.array(w.all_world2pix(G.ra[i0] + 21/3600/c0, G.dec[i0], 0)) - np.array(w.all_world2pix(G.ra[i0], G.dec[i0], 0)); n1 = np.array(w.all_world2pix(G.ra[i0], G.dec[i0] + 21/3600, 0)) - np.array(w.all_world2pix(G.ra[i0], G.dec[i0], 0))
    pts = [(X[i0] + a*e1[0] + b*n1[0], Y[i0] + a*e1[1] + b*n1[1]) for b in off for a in off]; M = np.array([prf(*q).ravel() for q in pts]); Mn = np.array([prf(X[k], Y[k]).ravel() for k in near]); SEC.append(dict(s=s, D=D, A=A, err=err, M=M, Mn=Mn, f0=f0, n=n, ph=[c[1] for c in C], X=X, Y=Y, oot=oot, e1=e1, n1=n1, ap=tp["ap"], used=used))
def chi(D, err, M):          # amplitude * PRF + constant, vectorised over trial positions; only positive amplitudes are allowed
    w = 1/err.ravel()**2; y = D.ravel(); S = w.sum(); yb = (w*y).sum()/S; mb = M @ w/S; yy = (w*(y - yb)**2).sum(); my = M @ (w*y) - mb*(w*y).sum(); mm = (M**2) @ w - mb**2*S; a = my/mm; return np.where(a > 0, yy - my**2/mm, yy), a, 1/np.sqrt(mm)
XX, YY = np.meshgrid(off*21, off*21)
def locate(images):          # joint fit over sectors: common sky offset, free amplitude per sector
    g = sum(chi(D, q["err"], q["M"])[0] for D, q in zip(images, SEC)); nb = sum(chi(D, q["err"], q["Mn"])[0] for D, q in zip(images, SEC)); j = int(np.argmin(g)); return XX.ravel()[j], YY.ravel()[j], g, nb
for q in SEC:
    c, a, e = chi(q["D"], q["err"], q["Mn"][near == i0]); g = chi(q["D"], q["err"], q["M"])[0]; p = np.exp(-0.5*(g - g.min())); p /= p.sum(); mx, my_ = (p*XX.ravel()).sum(), (p*YY.ravel()).sum(); print(f"S{q['s']}: events {q['used']}, template weight {q['n']:.0f} bins, {len(q['A'])} control phases; depth at target {a[0]/q['f0']*1e6:.0f}+-{e[0]/q['f0']*1e6:.0f} ppm ({a[0]/e[0]:.1f}s); chi2 {c[0]:.0f}/{q['D'].size-2}; offset E {mx:+.1f}+-{np.sqrt((p*(XX.ravel()-mx)**2).sum()):.1f} N {my_:+.1f}+-{np.sqrt((p*(YY.ravel()-my_)**2).sum()):.1f} arcsec")
bx, by, g, nb = locate([q["D"] for q in SEC]); p = np.exp(-0.5*(g - g.min())); p /= p.sum(); mx, my_ = (p*XX.ravel()).sum(), (p*YY.ravel()).sum(); sx, sy = np.sqrt((p*(XX.ravel() - mx)**2).sum()), np.sqrt((p*(YY.ravel() - my_)**2).sum()); k0 = int(np.nonzero(near == i0)[0][0])
print(f"JOINT ({len(SEC)} sectors): offset E {mx:+.2f}+-{sx:.2f} N {my_:+.2f}+-{sy:.2f} arcsec = {np.hypot(mx, my_):.2f} arcsec; chi2(target) - min = {nb[k0] - g.min():.1f}")
amp = np.array([chi(q["D"], q["err"], q["Mn"])[1] for q in SEC]); T = pd.DataFrame(dict(source=G.source_id[near].astype("int64"), sep=G.sep[near].round(1), G=G.phot_g_mean_mag[near].round(2), rp=G.rp[near].round(2), dchi2=(nb - nb[k0]).round(1), depth_needed=(np.mean([q["D"].sum()*0 + a_[k0]/q["f0"] for a_, q in zip(amp, SEC)])*10**(0.4*(G.rp[near] - G.rp[i0]))).round(4))); print(T[T.depth_needed < 1.2].sort_values("dchi2").head(8).to_string(index=False))
out = dict(tic=tic, P=P, offset=[mx, my_, sx, sy], table=T.to_dict("records"))
if INJ:                      # calibration: put the same transit at control phases on the target, or on the nearest neighbour that could produce it, and repeat the measurement
    cand = [k for k in range(len(near)) if k != k0 and T.depth_needed.iloc[k] < 1.0]; kn = min(cand, key=lambda k: G.sep[near[k]]); rng = np.random.default_rng(1); res = {}
    for name, k in (("target", k0), ("neighbour", kn)):
        o = []
        for _ in range(400):
            im = [q["A"][rng.integers(len(q["A"]))] + (amp[j][k0] if name == "target" else amp[j][k0])*q["Mn"][k].reshape(q["D"].shape) for j, q in enumerate(SEC)]; b = locate(im); o.append((b[0], b[1], b[3][kn] - b[3][k0]))
        o = np.array(o); res[name] = o; print(f"injected on {name:9s} ({G.sep[near[k]]:.1f} arcsec, G={G.phot_g_mean_mag[near[k]]:.1f}): recovered offset E {np.median(o[:,0]):+.1f} (sd {np.std(o[:,0]):.1f}) N {np.median(o[:,1]):+.1f} (sd {np.std(o[:,1]):.1f}); chi2(neighbour)-chi2(target): median {np.median(o[:,2]):+.1f}, 1-99% {np.percentile(o[:,2],1):+.1f}..{np.percentile(o[:,2],99):+.1f}")
    ob = nb[kn] - nb[k0]; dp = (np.median(res['target'][:,2]) - np.median(res['neighbour'][:,2]))/np.sqrt(0.5*(np.var(res['target'][:,2]) + np.var(res['neighbour'][:,2]))); print(f"separation of the two hypotheses in the injections: d' = {dp:.2f}"); print(f"observed chi2(neighbour)-chi2(target) = {ob:+.1f}: fraction of target injections at or below it {np.mean(res['target'][:,2] <= ob):.3f}; fraction of neighbour injections at or above it {np.mean(res['neighbour'][:,2] >= ob):.4f}"); out.update(neighbour=int(near[kn]), observed=float(ob), inj_target=res["target"].tolist(), inj_neighbour=res["neighbour"].tolist())
np.savez_compressed(f"results/loc2_{tic}_{P:.3f}{os.environ.get('TAG', '')}.npz", off=off, g=g, nb=nb, near=near, meta=json.dumps(out, default=float), secs=[q["s"] for q in SEC], **{f"s{q['s']}_{k}": q[k] for q in SEC for k in ("D", "err", "oot", "X", "Y", "ap", "f0", "e1", "n1")})
