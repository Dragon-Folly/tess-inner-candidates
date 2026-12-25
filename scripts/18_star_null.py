"""Star-specific false-alarm rate: the survey search repeated on scrambled light curves of one star.
Every sector is circularly shifted by a random amount, which keeps the red noise and the gaps but destroys phase coherence between sectors.
usage: 18_star_null.py TIC n_scrambles n_workers "P:t0:dur,..(always masked)" "P:t0:dur (candidate; masked too if last arg = mask)" keep|mask"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, time, json, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import io, clean, bls, fastbls, vet
tic, N, W = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); known = [tuple(map(float, x.split(":"))) for x in sys.argv[4].split(",") if x]; cand = tuple(map(float, sys.argv[5].split(":"))); mode = sys.argv[6]
BIN, WIN, PMAX = 6/1440., 0.4, 16.0
def intr(x, sig, pad=0.015):
    m = np.zeros(len(x), bool)
    for p, t, u in sig: m |= np.abs(vet.phase_offset(x, p, t)[0]) < 0.75*u + pad
    return m
def setup():
    global lc, rho, keep
    S = pd.read_csv("data/catalogs/mdwarf_sample.csv").set_index("ID"); rho = float(S.rho_s[tic]); d, _ = io.load_star(tic, "data/lc_short"); lc = clean.prepare(d, binsize=BIN, window=WIN, mask=(lambda x: intr(x, known)) if known else None); keep = ~intr(lc["t"], known + ([cand] if mode == "mask" else []))
def best(flux, n=3):
    r = fastbls.fastbls(lc, rho, pmax=PMAX, keep=keep, flux=flux); sd = bls.sde(r); sc = sd.copy(); o = []
    for _ in range(n):
        j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=keep, flux=flux), keep=keep, flux=flux); o.append((v["snr_pink"], float(sd[j]), v["period"], v.get("snr_wo_best", 0), v["n_tr"], v["dur_ratio"])); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
    return max(o, key=lambda x: x[0]), max(x[1] for x in o)
def job(seed):
    rng = np.random.default_rng(seed); fs = lc["f"].copy()
    for s in np.unique(lc["sector"]): i = np.nonzero((lc["sector"] == s) & keep)[0]; fs[i] = np.roll(fs[i], rng.integers(len(i)))
    return best(fs)
if __name__ == "__main__":
    t = time.time(); setup()
    if mode == "keep": b, _ = best(lc["f"]); print(f"real data, same code path: S/N {b[0]:.2f} SDE {b[1]:.2f} P {b[2]:.5f} jackknife {b[3]:.1f} n {b[4]}")
    with mp.get_context("spawn").Pool(W, initializer=setup) as p: R = p.map(job, range(1000*(mode == "mask"), 1000*(mode == "mask") + N), chunksize=4)
    a = np.array([[*r[0], r[1]] for r in R]); np.save(f"results/null_{tic}_{mode}.npy", a); print(f"{mode}: {N} scrambles in {time.time()-t:.0f} s; S/N max {a[:,0].max():.2f}, 50/90/99%: {np.percentile(a[:,0], [50, 90, 99]).round(2)}; SDE max {a[:,1].max():.2f}, 50/90/99% {np.percentile(a[:,1], [50, 90, 99]).round(2)}")
    for x, y in ((7, 8), (7.5, 8.5), (8, 9), (8.3, 9.4)): print(f"  S/N>={x} and SDE>={y}: {np.sum((a[:,0] >= x) & (a[:,1] >= y))}/{N}")
