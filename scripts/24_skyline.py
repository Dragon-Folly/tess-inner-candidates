"""Common-mode systematics: hour-binned significance of every star, and the fraction of stars in the same part of the sky that dip at the same time.
usage: 24_skyline.py LCDIR SAMPLE.csv OUT.npz window_d nproc"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, pathlib, time, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import clean
LCD, SAM, OUT, WIN, NP = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]); B = 10/1440.; H0 = 1300.0
def one(t):
    try:
        z = np.load(LCD/f"tic{t}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=np.zeros(len(z["time"]), "i4")); lc = clean.prepare(d, binsize=B, window=WIN); h = np.floor((lc["t"] - H0)*24).astype(int); u, inv, c = np.unique(h, return_inverse=True, return_counts=True)
        m = np.bincount(inv, (lc["f"] - 1)/lc["sig"])/c; return t, u[c >= 4].astype("i4"), (m*np.sqrt(c))[c >= 4].astype("f4")
    except Exception as e: return t, None, None
if __name__ == "__main__":
    S = pd.read_csv(SAM).set_index("ID"); have = [int(p.stem[3:]) for p in LCD.glob("tic*.npz")]; t0 = time.time()
    with mp.get_context("spawn").Pool(NP) as p: R = [r for r in p.imap_unordered(one, have, chunksize=16) if r[1] is not None]
    tic = np.concatenate([np.full(len(r[1]), r[0], "i8") for r in R]); np.savez(OUT, tic=tic, hour=np.concatenate([r[1] for r in R]), z=np.concatenate([r[2] for r in R]), stars=np.array([r[0] for r in R]), ra=S.ra.reindex([r[0] for r in R]).to_numpy(), dec=S.dec.reindex([r[0] for r in R]).to_numpy(), H0=H0); print(len(R), "stars", round(time.time() - t0), "s")
