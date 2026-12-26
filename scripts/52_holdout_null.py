"""Do false alarms pass the split-data test? Every scrambled light curve of 44 that gave a signal passing all cuts is searched again in its earlier sectors only, and the transits predicted for the later sectors are measured there, exactly as for the real signal (33_holdout.py, A->B).
usage: 52_holdout_null.py workers [min S/N] [min SDE]"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, time, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import clean, bls, fastbls, vet
CFG = dict(FGK=("data/catalogs/fgk_sample.csv", "data/lc_fgk", "results/fgk"), TOI=("data/catalogs/toihost_sample.csv", "data/lc_toi", "results/toihost"))
def job(a):
    name, tic, k, Pfull, snr, sde, spass = a; CSV, LCD, RES = CFG[name]
    try:
        rho = float(pd.read_csv(CSV).set_index("ID").rho_s[tic]); z = np.load(f"{LCD}/tic{tic}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=np.zeros(len(z["time"]), "i4")); found = json.load(open(f"{RES}/tic{tic}.json"))["found"]
        def intr(x):
            m = np.zeros(len(x), bool)
            for f in found: m |= np.abs(vet.phase_offset(x, f["period"], f["t0"])[0]) < 0.75*f["dur"] + 0.02
            return m
        lc = clean.prepare(d, binsize=10/1440, window=0.75, mask=intr if found else None, trim=True); keep = ~intr(lc["t"]); rng = np.random.default_rng([int(tic), 1000 + k]); fs = lc["f"].copy()      # same seed as in 44: the same scrambled light curve
        for s in np.unique(lc["sector"]):
            i = np.nonzero((lc["sector"] == s) & keep)[0]
            if len(i): fs[i] = np.roll(fs[i], rng.integers(len(i)))
        S = np.unique(lc["sector"]); nb = max(1, int(round(len(S)/3))); B = S[-nb:]; inB = np.isin(lc["sector"], B)
        if len(S) < 2: return None
        kA = keep & ~inB; base = np.ptp(lc["t"][kA]); r = fastbls.fastbls(lc, rho, keep=kA, flux=fs, pmin=0.5, pmax=min(25.0, base/2.2)); sd = bls.sde(r); sc = sd.copy(); c = []
        for _ in range(3): j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=kA, flux=fs), keep=kA, flux=fs); v["sde"] = float(sd[j]); c.append(v); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
        v = max(c, key=lambda q: q["snr_pink"]); g = keep & inB; t, f, sg = lc["t"][g], fs[g], lc["sig"][g]; b = vet.red_noise(t, f, sg, v["dur"], lc["binsize"]); e = vet.events(t, f, sg, v["period"], v["t0"], v["dur"], lc["binsize"], b); W = 1/e["err"]**2 if len(e["depth"]) else np.array([])
        return dict(sample=name, tic=tic, k=k, search_pass=spass, snr=snr, sde=sde, P=Pfull, n_sectors=len(S), P_A=v["period"], snr_A=v["snr_pink"], sde_A=v["sde"], same=abs(v["period"]/Pfull - 1) < 0.003, n_B=len(W), sigma_B=float(np.sum(W*e["depth"])/W.sum()**0.5) if len(W) else np.nan)
    except Exception as x: return dict(sample=name, tic=tic, k=k, error=repr(x))
if __name__ == "__main__":
    W, a, b = int(sys.argv[1]), float((sys.argv[2:] + ["7"])[0]), float((sys.argv[3:] + ["7.5"])[0]); J = []; t0 = time.time()
    for n in CFG: d = pd.read_parquet(f"results/null_sample_{n}.parquet"); g = d[vet.cuts(d) & (d.snr_pink > a) & (d.sde > b) & (d.search_pass == 1)]; J += [(n, int(r.tic), int(r.k), r.period, r.snr_pink, r.sde, int(r.search_pass)) for r in g.itertuples()]
    print(len(J), "false alarms from scrambled light curves (first search pass)", flush=True)
    with mp.get_context("spawn").Pool(W) as p: R = pd.DataFrame([x for x in p.imap_unordered(job, J) if x])
    R.to_csv("results/holdout_null.csv", index=False); print(f"{len(R)} tested in {time.time()-t0:.0f} s; errors {int(R.error.notna().sum()) if 'error' in R else 0}"); R = R[R.sigma_B.notna()]
    print(f"later sectors at the predicted times: median {R.sigma_B.median():.1f} sigma; >=3: {(R.sigma_B >= 3).sum()}, >=4: {(R.sigma_B >= 4).sum()}, >=5: {(R.sigma_B >= 5).sum()}, >=6.1 (TOI-1892): {(R.sigma_B >= 6.1).sum()} of {len(R)}; same period found in the earlier sectors: {int(R.same.sum())}"); print(R.sort_values("sigma_B", ascending=False).head(12).round(3).to_string(index=False))
