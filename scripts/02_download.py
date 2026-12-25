"""Download light curves of the N highest-ranked hosts (>=12 sectors)."""
import sys, time, pathlib, concurrent.futures as cf, pandas as pd
from transitsearch import io
cat, out, n = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), int(sys.argv[3])
idx = io.load_index(cat/"sector_index.json"); h = pd.read_csv(cat/"hosts_ranked.csv")
h = h[h.n_sec >= 12].head(n); t0 = time.time()
pool = cf.ThreadPoolExecutor(40)
def star(r): 
    f = io.download_star(r.tid, [int(s) for s in r.sectors.split()], idx, out, pool); return r.toi, f
with cf.ThreadPoolExecutor(5) as ex:
    for k, (toi, f) in enumerate(ex.map(star, h.itertuples())): print(f"{k+1:3d}/{len(h)} TOI-{toi} {f.name} {f.stat().st_size/1e6:.1f} MB  t={time.time()-t0:.0f}s", flush=True)
print("DONE", flush=True)
