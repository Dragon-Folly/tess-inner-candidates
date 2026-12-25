"""Download (quality==0 cadences only) all 2-min sectors of the best N FGK stars. usage: 21_fgk_download.py N_STARS OUTDIR"""
import os, sys, time, io as _io, pathlib, http.client, threading, queue, multiprocessing as mp, numpy as np, pandas as pd
from transitsearch import io
CAT = pathlib.Path("data/catalogs"); N, OUT = int(sys.argv[1]), pathlib.Path(sys.argv[2]); idx = io.load_index(CAT/"sector_index.json"); HOST = "stpubdata.s3.amazonaws.com"
def worker(tics, sectors, nthr=10):
    from astropy.io import fits
    q = queue.Queue(); [q.put(t) for t in tics]
    def th():
        c = http.client.HTTPSConnection(HOST, timeout=60)
        while True:
            try: t = q.get_nowait()
            except queue.Empty: return
            fn = OUT/f"tic{t}.npz"
            if fn.exists(): continue
            T, F, Q, M, fail = [], [], [], [], False
            for s in sectors[t]:
                b, done = None, False
                for k in range(5):
                    try:
                        c.request("GET", "/" + io.product_key(t, s, idx), headers={"User-Agent": "transit-search/1.0"}); r = c.getresponse(); x = r.read(); b = x if r.status == 200 else None; done = True; break
                    except Exception: c.close(); time.sleep(1 + k); c = http.client.HTTPSConnection(HOST, timeout=60)
                fail |= not done
                if b is None: continue
                try:
                    with fits.open(_io.BytesIO(b), memmap=False) as h:
                        d = h[1].data; t_ = np.asarray(d["TIME"]).astype("f8"); f_ = np.asarray(d["PDCSAP_FLUX"]).astype("f4"); ok = np.isfinite(t_) & np.isfinite(f_) & (np.asarray(d["QUALITY"]) == 0)
                        T.append(t_[ok]); F.append(f_[ok]); Q.append(np.full(ok.sum(), s, "i2")); M.append([s, float(h[1].header.get("CROWDSAP") or np.nan), float(h[1].header.get("CDPP1_0") or np.nan)])
                except Exception as e: print("bad file", t, s, repr(e)[:80], flush=True)
            if not T or fail: print("incomplete", t, flush=True); continue
            tmp = OUT/f".tic{t}.npz"; np.savez(tmp, time=np.concatenate(T), flux=np.concatenate(F), sector=np.concatenate(Q), meta=np.array(M)); tmp.rename(fn)
    X = [threading.Thread(target=th) for _ in range(nthr)]; [x.start() for x in X]; [x.join() for x in X]
if __name__ == "__main__":
    S = pd.read_csv(os.environ.get("SAMPLE", CAT/"fgk_sample.csv")).set_index("ID").iloc[:N]; sec = {int(t): [int(x) for x in v.split()] for t, v in S.sectors.items()}; tics = list(sec); print("FGK sample:", len(S), "stars,", S.n_sec.sum(), "star-sectors", flush=True); t0 = time.time(); n = 4
    P = [mp.Process(target=worker, args=(tics[i::n], sec)) for i in range(n)]; [p.start() for p in P]
    while any(p.is_alive() for p in P): time.sleep(20); print(f"t={time.time()-t0:.0f}s files={len(list(OUT.glob('tic*.npz')))}", flush=True)
    print("DOWNLOAD DONE", flush=True)
