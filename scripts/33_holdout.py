"""Hold-out test: find the signal in one part of the data, predict its transits in the other part, and measure the depth there without any re-fitting.
usage: 33_holdout.py TIC "known masked P:t0:dur,.." "sectors of part A" "sectors of part B" """
import sys, json, numpy as np, pandas as pd
from transitsearch import clean, bls, fastbls, vet
tic = int(sys.argv[1]); known = [tuple(map(float, x.split(":"))) for x in sys.argv[2].split(",") if x]; A, B_ = ([int(s) for s in a.split()] for a in sys.argv[3:5]); rho = float(pd.read_csv("data/catalogs/toihost_sample.csv").set_index("ID").rho_s[tic]); z = np.load(f"data/lc_short/tic{tic}.npz"); D = {k: z[k] for k in ("time", "flux", "sector", "quality")}
def intr(x, sig, m=0.75, pad=0.02):
    o = np.zeros(len(x), bool)
    for p, t, u in sig: o |= np.abs(vet.phase_offset(x, p, t)[0]) < m*u + pad
    return o
def prep(S): g = np.isin(D["sector"], S); return clean.prepare({k: v[g] for k, v in D.items()}, binsize=10/1440, window=0.75, mask=lambda x: intr(x, known), trim=True)
out = {}
for name, tr, te in (("A->B", A, B_), ("B->A", B_, A)):
    lc = prep(tr); k = ~intr(lc["t"], known); r = fastbls.fastbls(lc, rho, pmin=0.5, pmax=25.0, keep=k); sd = bls.sde(r); sc = sd.copy(); top = []
    for _ in range(3): j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=k), keep=k); top.append((float(sd[j]), v)); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
    print(f"{name}: searched S{tr}; best peaks: " + "; ".join(f"P {v['period']:.5f} d (S/N {v['snr_pink']:.1f}, SDE {s:.1f}, {v['n_tr']} transits)" for s, v in top)); s, v = max(top, key=lambda q: q[1]["snr_pink"]); P, t0, dur = v["period"], v["t0"], v["dur"]
    lt = prep(te); kt = ~intr(lt["t"], known); t, f, sg = lt["t"][kt], lt["f"][kt], lt["sig"][kt]; b = vet.red_noise(t, f, sg, dur, lt["binsize"]); e = vet.events(t, f, sg, P, t0, dur, lt["binsize"], b); W = 1/e["err"]**2; d, er = np.sum(W*e["depth"])/W.sum(), W.sum()**-0.5
    # how often does a random phase of the same period do as well in the test sectors?
    rng = np.random.default_rng(3); q = []
    for u in rng.uniform(dur, P - dur, 4000): x = vet.events(t, f, sg, P, t0 + u, dur, lt["binsize"], b); w = 1/x["err"]**2; q.append(np.sum(w*x["depth"])/w.sum()**0.5 if len(w) else 0)
    print(f"   prediction tested in S{te}: P {P:.5f} t0 {t0:.4f} dur {dur*24:.2f} h -> depth {d*1e6:.0f} +- {er*1e6:.0f} ppm ({d/er:.1f} sigma, {len(W)} transits); random phases as deep or deeper: {np.mean(np.array(q) >= d/er)*100:.2f}%"); out[name] = dict(top=[(s, v["period"], v["snr_pink"], v["n_tr"]) for s, v in top], depth=d*1e6, err=er*1e6, n=len(W), random=float(np.mean(np.array(q) >= d/er)))
json.dump(out, open(f"results/holdout_{tic}.json", "w"), default=float)
# Backwards test. A short training set cannot predict a phase hundreds of cycles away, so the period is left free inside its uncertainty (+- a quarter duration over the training span),
# and exactly the same freedom is given to randomly shifted copies of the test sectors.
tr, te = B_, A; s, v = max(((s, v) for s, v in top), key=lambda q: q[1]["snr_pink"]); P0, dur = v["period"], v["dur"]; lc = prep(tr); n_c = max((lc["t"].max() - lc["t"].min())/P0, 1); tm = v["t0"] + np.round((lc["t"].mean() - v["t0"])/P0)*P0; lt = prep(te); kt = ~intr(lt["t"], known); t, f, sg = lt["t"][kt], lt["f"][kt], lt["sig"][kt]; b = vet.red_noise(t, f, sg, dur, lt["binsize"]); dP = 0.25*dur/n_c*2; span = abs(t.min() - tm)/P0; grid = np.arange(P0 - dP, P0 + dP, 0.12*dur/span)
def scan(shift):
    o = (-9, 0, 0, 0)
    for P in grid:
        x = vet.events(t, f, sg, P, tm + shift, dur, lt["binsize"], b)
        if len(x["depth"]) > 1: w = 1/x["err"]**2; z_ = np.sum(w*x["depth"])/w.sum()**0.5; o = max(o, (z_, P, np.sum(w*x["depth"])/w.sum()*1e6, len(w)))
    return o
best = scan(0.0); rng = np.random.default_rng(5); null = np.array([scan(u)[0] for u in rng.uniform(dur, P0 - dur, 1000)]); print(f"backwards with free period: trained on S{tr} (P {P0:.5f} +- {dP:.5f}, {len(grid)} trial periods) -> S{te}: best P {best[1]:.5f}, depth {best[2]:.0f} ppm, {best[0]:.1f} sigma, {best[3]} transits; shifted copies: median {np.median(null):.1f}, 99% {np.percentile(null, 99):.1f}, max {null.max():.1f}; as good: {np.mean(null >= best[0])*100:.1f}%")
out["B->A, free period"] = dict(P_range=dP, trials=len(grid), sigma=best[0], P=best[1], depth=best[2], n=best[3], null_median=float(np.median(null)), null_99=float(np.percentile(null, 99)), null_max=float(null.max()), frac=float(np.mean(null >= best[0]))); json.dump(out, open(f"results/holdout_{tic}.json", "w"), default=float)
