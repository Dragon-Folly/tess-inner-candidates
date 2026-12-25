"""Injection-recovery for one star: transits are injected into the 2-minute light curve and go through the same cleaning, detrending and blind search as the survey. "above_limits": S/N >= 7.5 and SDE >= 8; "found": also passes the quality cuts of the survey. A detection at 1/3, 1/2, 2 or 3 times the injected period counts.
usage: 34_injection.py TIC "known signals to mask P:t0:dur,.." n workers R_star rho_cgs Rmin Rmax"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, time, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import clean, bls, fastbls, vet, fit
tic, N, W = int(sys.argv[1]), int(sys.argv[3]), int(sys.argv[4]); known = [tuple(map(float, x.split(":"))) for x in sys.argv[2].split(",") if x]; RS, RHO, RLO, RHI = map(float, sys.argv[5:9]); PMIN, PMAX = 0.5, 25.0
def intr(x):
    m = np.zeros(len(x), bool)
    for p, t, u in known: m |= np.abs(vet.phase_offset(x, p, t)[0]) < 0.75*u + 0.02
    return m
def setup():
    global D, rho, cd
    rho = float(pd.read_csv("data/catalogs/toihost_sample.csv").set_index("ID").rho_s[tic]); z = np.load(f"data/lc_short/tic{tic}.npz"); g = (z["quality"] == 0) & np.isfinite(z["flux"]) & np.isfinite(z["time"]); D = {k: z[k][g] for k in ("time", "flux", "sector", "quality")}
def job(seed):
    rng = np.random.default_rng(seed); P = np.exp(rng.uniform(np.log(PMIN), np.log(PMAX))); rp = np.exp(rng.uniform(np.log(RLO), np.log(RHI))); b = rng.uniform(0, 0.9); t0 = D["time"].min() + rng.uniform(0, P); k = rp/(RS*109.076); near = np.abs(vet.phase_offset(D["time"], P, t0)[0]) < 0.6*fit.t14(P, k, 0.0, RHO)
    fl = D["flux"].astype("f8").copy(); fl[near] *= fit.model(D["time"][near], P, t0, k, b, RHO, (0.33, 0.23)); nt = len(np.unique(vet.phase_offset(D["time"][near], P, t0)[1])) if near.any() else 0
    lc = clean.prepare(dict(D, flux=fl), binsize=10/1440, window=0.75, mask=intr, trim=True); keep = ~intr(lc["t"]); r = fastbls.fastbls(lc, rho, pmin=PMIN, pmax=PMAX, keep=keep); sd = bls.sde(r); sc = sd.copy(); o = (0, 0, 0) + (np.nan,)*len(vet.CUTS)
    for _ in range(3):
        j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=keep), keep=keep); q = v["period"]/P; hit = min(abs(q - 1), abs(q*2 - 1), abs(q/2 - 1), abs(q*3 - 1), abs(q/3 - 1)) < 0.002
        if hit and v["snr_pink"] > o[0]: o = (v["snr_pink"], float(sd[j]), v["period"], *(v.get(c, np.nan) for c in vet.CUTS))
        sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
    return (P, rp, b, t0, nt, *o)
if __name__ == "__main__":
    t = time.time(); setup()
    with mp.get_context("spawn").Pool(W, initializer=setup) as p: R = np.array(p.map(job, range(N), chunksize=8))
    T = pd.DataFrame(R, columns=["P", "Rp", "b", "t0", "ntr", "snr", "sde", "Prec", *vet.CUTS]).astype(float); T["above_limits"] = (T.snr >= 7.5) & (T.sde >= 8); T["found"] = T.above_limits & vet.cuts(T.assign(snr_pink=T.snr)); T.to_csv(f"results/injections_{tic}.csv", index=False); print(f"{N} injections in {time.time()-t:.0f} s; above the limits {T.above_limits.sum()}, also past all cuts {T.found.sum()}"); T["pb"] = pd.cut(T.P, [0.5, 1.5, 4, 8, 12, 17, 25]); T["rb"] = pd.cut(T.Rp, np.round(np.geomspace(RLO, RHI, 8), 2)); print((T.pivot_table(index="rb", columns="pb", values="found", observed=False)*100).round(0).to_string())
