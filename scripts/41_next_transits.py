"""Predicted mid-transit times (UTC) of both inner signals for 2027, from the joint-fit posteriors. Writes results/next_transits.csv."""
import numpy as np, pandas as pd
from astropy.time import Time
rows = []
for key, lab in (("1892", "TOI-1892 9.55 d"), ("4298", "TOI-4298 9.995 d")):
    z = np.load(f"results/fit_{key}_prior.npz"); S, n = z["samples"], list(z["names"]); T, P = S[:, n.index("T_b")], S[:, n.index("P_b")]; lo, hi = Time("2027-01-01").jd - 2457000, Time("2028-01-01").jd - 2457000; k0 = int(np.ceil((lo - np.median(T))/np.median(P)))
    for k in range(k0, k0 + 60):
        t = T + k*P; m = np.median(t)
        if m > hi: break
        rows.append(dict(signal=lab, bjd_tdb=round(m + 2457000, 4), utc=Time(m + 2457000, format="jd", scale="tdb").utc.iso[:16], sigma_min=round(float(t.std()*1440), 1)))
R = pd.DataFrame(rows); R.to_csv("results/next_transits.csv", index=False); print(R.groupby("signal").agg(n=("utc", "size"), first=("utc", "first"), last=("utc", "last"), s0=("sigma_min", "first"), s1=("sigma_min", "last")).to_string()); print(R[R.signal.str.contains("4298")].head(6).to_string())
