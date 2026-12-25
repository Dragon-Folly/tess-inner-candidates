"""Find every 2-min sector (S1-S109) for the planet-like shortlist and download the light curves."""
import sys, json, time, pathlib, urllib.request, urllib.error, concurrent.futures as cf, numpy as np, pandas as pd
from transitsearch import io
CAT, OUT = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True); idx = io.load_index(CAT/"sector_index.json")
R = pd.read_csv(CAT/"shortlist.csv"); known_dup = R.near_toi.fillna("").apply(lambda s: False)
sel = R[(R.P > 1.2) & (R.Teff < 6400) & (R.contam.fillna(0) < 0.5) & (R.SES/R.MES < 0.72)].copy()
def exists(a):
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(io.S3 + io.product_key(a[0], a[1], idx), method="HEAD"), timeout=20): return True
        except urllib.error.HTTPError: return False
        except Exception: pass
    return False
tics = sorted(sel.tic.unique()); jobs = [(int(t), s) for t in tics for s in sorted(idx)]
with cf.ThreadPoolExecutor(96) as ex: ok = list(ex.map(exists, jobs))
S = {t: [s for (a, s), k in zip(jobs, ok) if a == t and k] for t in tics}; (CAT/"shortlist_sectors.json").write_text(json.dumps({str(k): v for k, v in S.items()}))
last = {"01-96": 96, "14-86": 86, "02-72": 72, "14-78": 78, "01-69": 69, "01-92": 92}
for r in sel.itertuples(): print(f"{r.tic:>10d} P={r.P:8.4f} run={r.run} nsec={len(S[r.tic]):2d} new sectors after the SPOC run: {[s for s in S[r.tic] if s > last[r.run]]}")
t0 = time.time(); pool = cf.ThreadPoolExecutor(40)
with cf.ThreadPoolExecutor(6) as ex: list(ex.map(lambda t: io.download_star(t, S[t], idx, OUT, pool), [int(t) for t in tics]))
print(f"downloaded {len(tics)} stars in {time.time()-t0:.0f}s")
