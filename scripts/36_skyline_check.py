"""Do other stars in the same part of the sky dip at the same times? usage: 36_skyline_check.py "TIC:ra:dec:P:t0:dur[:first_time]" ... """
import sys, numpy as np
from transitsearch import vet
K = vet.Skyline("results/skyline_fgk.npz"); lo, hi = K.H0 + K.hour.min()/24, K.H0 + K.hour.max()/24
for a in sys.argv[1:]:
    x = a.split(":"); tic = int(x[0]); ra, dec, P, t0, dur = map(float, x[1:6]); n = np.arange(np.ceil((lo - t0)/P), np.floor((hi - t0)/P) + 1); tc = t0 + n*P; r = K.check(ra, dec, tc, dur, tic); g = r[:, 1] >= 8
    # reference: same star field at other phases of the same period
    ref = np.concatenate([(lambda q: q[q[:, 1] >= 8, 0])(K.check(ra, dec, tc + u*P, dur, tic)) for u in np.linspace(0.08, 0.92, 22)]); f = r[g, 0]; print(f"TIC {tic} P={P}: {g.sum()} transit times with >= 8 comparison stars (median {np.median(r[g, 1]):.0f}); mean fraction of stars dipping together {f.mean()*100:.1f}% against {ref.mean()*100:.1f}% (95th percentile {np.percentile(ref, 95)*100:.1f}%) at other phases; worst: " + ", ".join(f"{t:.1f} ({q*100:.0f}% of {m:.0f})" for q, t, m in sorted(zip(f, tc[g], r[g, 1]), reverse=True)[:4]))
