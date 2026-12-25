"""Star-specific false-alarm rate for an FGK target: the survey search repeated on scrambled light curves of one star.
Every sector is circularly shifted by a random amount (red noise and gaps kept, phase coherence between sectors destroyed).
usage: 29_star_null_fgk.py TIC n workers "P:t0:dur,.. (always masked)" "P:t0:dur (candidate)" keep|mask SAMPLE.csv LCDIR"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, time, numpy as np, pandas as pd, pathlib, multiprocessing as mp
from transitsearch import clean, bls, fastbls, vet
tic, N, W = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); known = [tuple(map(float, x.split(":"))) for x in sys.argv[4].split(",") if x]; cand = tuple(map(float, sys.argv[5].split(":"))); mode, SAMPLE, LCD = sys.argv[6:9]; BIN, WIN, PMIN, PMAX = 10/1440., 0.75, 0.5, 25.0
def intr(x, sig, pad=0.02):
    m = np.zeros(len(x), bool)
    for p, t, u in sig: m |= np.abs(vet.phase_offset(x, p, t)[0]) < 0.75*u + pad
    return m
def setup():
    global lc, rho, keep
    S = pd.read_csv(SAMPLE).set_index("ID"); rho = float(S.rho_s[tic]); z = np.load(pathlib.Path(LCD)/f"tic{tic}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=z["quality"] if "quality" in z.files else np.zeros(len(z["time"]), "i4"))
    lc = clean.prepare(d, binsize=BIN, window=WIN, mask=(lambda x: intr(x, known)) if known else None, trim=True); keep = ~intr(lc["t"], known + ([cand] if mode == "mask" else []))
def best(flux, n=3):
    r = fastbls.fastbls(lc, rho, pmin=PMIN, pmax=PMAX, keep=keep, flux=flux); sd = bls.sde(r); sc = sd.copy(); o = []
    for _ in range(n):
        j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=keep, flux=flux), keep=keep, flux=flux); o.append((v["snr_pink"], float(sd[j]), v["period"], v.get("snr_wo_best", 0), v["n_tr"], v["dur_ratio"])); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
    return max(o, key=lambda x: x[0]), max(x[1] for x in o)
def job(seed):
    rng = np.random.default_rng(seed); fs = lc["f"].copy()
    for s in np.unique(lc["sector"]): i = np.nonzero((lc["sector"] == s) & keep)[0]; fs[i] = np.roll(fs[i], rng.integers(len(i)))
    return best(fs)
if __name__ == "__main__":
    t = time.time(); setup()
    if mode == "keep": b, m = best(lc["f"]); print(f"real data, same code path: S/N {b[0]:.2f} SDE {b[1]:.2f} P {b[2]:.5f} jackknife {b[3]:.1f} n {b[4]}")
    with mp.get_context("spawn").Pool(W, initializer=setup) as p: R = p.map(job, range(1000000*(mode == "mask"), 1000000*(mode == "mask") + N), chunksize=8)
    a = np.array([[*r[0], r[1]] for r in R]); np.save(f"results/null_{tic}_{mode}.npy", a); print(f"{mode}: {N} scrambles in {time.time()-t:.0f} s; S/N max {a[:,0].max():.2f}, 50/90/99%: {np.percentile(a[:,0], [50, 90, 99]).round(2)}; SDE max {a[:,1].max():.2f}, 50/90/99% {np.percentile(a[:,1], [50, 90, 99]).round(2)}")
    for x, y in ((6.5, 7), (7, 7.5), (7.5, 8), (8, 8.5), (8, 11)): print(f"  S/N>={x} and SDE>={y}: {np.sum((a[:,0] >= x) & (a[:,1] >= y))}/{N}")
