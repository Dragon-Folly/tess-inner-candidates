"""Cross-check of the two search codes on the two light curves in this repository: reference BLS against Astropy's BoxLeastSquares, and the fast survey version against the reference.
usage: test_bls.py        (about a minute)"""
import os; os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import time, numpy as np
from astropy.timeseries import BoxLeastSquares
from transitsearch import bls, clean, fastbls
ok = True
for tic, rho in ((63698669, 2.663), (146282666, 0.88)):
    z = np.load(f"data/lc_short/tic{tic}.npz"); d = {k: z[k] for k in z.files}; d.setdefault("quality", np.zeros(len(d["time"]), "i4")); lc = clean.prepare(d, binsize=10/1440, window=0.75, trim=True)
    t = time.time(); q = bls.bls(lc, rho, pmin=5, pmax=16); t1 = time.time(); r = fastbls.fastbls(lc, rho, pmin=5, pmax=16); t2 = time.time(); K, k = int(np.argmax(q["snr"])), int(np.argmax(r["snr"]))
    b = BoxLeastSquares(lc["t"], lc["f"], dy=lc["sig"]); i = np.r_[K, np.random.default_rng(1).choice(len(q["period"]), 200, replace=False)]; a = np.array([np.max(b.power([q["period"][j]], q["dur"][j], objective="snr", oversample=8).power) for j in i])/q["snr"][i]
    o, p = np.argsort(q["period"]), np.argsort(r["period"]); x = np.interp(q["period"][o], r["period"][p], r["snr"][p])/q["snr"][o]; hi = q["snr"][o] > 6
    print(f"TIC {tic}: reference {t1-t:.1f} s, best P = {q['period'][K]:.4f} d (S/N {q['snr'][K]:.2f}); fast {t2-t1:.1f} s, best P = {r['period'][k]:.4f} d (S/N {r['snr'][k]:.2f})"); print(f"   Astropy / reference at the best period {a[0]:.3f}, at 200 random periods {np.median(a[1:]):.3f}; fast / reference: best peak {r['snr'][k]/q['snr'][K]:.3f}, all periods with S/N > 6 {np.median(x[hi]):.3f} ({hi.sum()} periods)")
    ok &= abs(a[0] - 1) < 0.02 and abs(r["snr"][k]/q["snr"][K] - 1) < 0.05
print("PASS" if ok else "FAIL")
