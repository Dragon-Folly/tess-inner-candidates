"""Download (quality==0 cadences only) all 2-min sectors for the survey sample."""
import sys, time, json, io as _io, pathlib, http.client, threading, queue, multiprocessing as mp, numpy as np, pandas as pd
from transitsearch import io
CAT, OUT = map(pathlib.Path, sys.argv[1:3]); idx = io.load_index(CAT/"sector_index.json"); HOST = "stpubdata.s3.amazonaws.com"
def sample():
    S = pd.read_csv(CAT/"mdwarf_sample.csv").set_index("ID"); return S[(S.snr_exp > 7) & (S.n_sec >= 2) & (S.n_new/S.n_sec >= 0.15)]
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
            T, F, Q, M = [], [], [], []
            for s in sectors[t]:
                b = None
                for k in range(4):
                    try:
                        c.request("GET", "/" + io.product_key(t, s, idx), headers={"User-Agent": "transit-search/1.0"}); r = c.getresponse(); x = r.read()
                        b = x if r.status == 200 else None; break
                    except Exception: c.close(); time.sleep(1 + k); c = http.client.HTTPSConnection(HOST, timeout=60)
                if b is None: continue
                try:
                    with fits.open(_io.BytesIO(b), memmap=False) as h:
                        d = h[1].data; t_ = np.asarray(d["TIME"]).astype("f8"); f_ = np.asarray(d["PDCSAP_FLUX"]).astype("f4"); ok = np.isfinite(t_) & np.isfinite(f_) & (np.asarray(d["QUALITY"]) == 0)
                        T.append(t_[ok]); F.append(f_[ok]); Q.append(np.full(ok.sum(), s, "i2")); M.append([s, float(h[1].header.get("CROWDSAP") or np.nan), float(h[1].header.get("CDPP1_0") or np.nan)])
                except Exception as e: print("bad file", t, s, repr(e)[:80], flush=True)
            if not T: continue
            tmp = OUT/f".tic{t}.npz"; np.savez(tmp, time=np.concatenate(T), flux=np.concatenate(F), sector=np.concatenate(Q), meta=np.array(M)); tmp.rename(fn)
    X = [threading.Thread(target=th) for _ in range(nthr)]; [x.start() for x in X]; [x.join() for x in X]
if __name__ == "__main__":
    S = sample(); print("survey sample:", len(S), "stars,", S.n_sec.sum(), "star-sectors", flush=True); sec = {int(t): [int(x) for x in v.split()] for t, v in S.sectors.items()}; tics = list(sec); t0 = time.time(); n = 4
    P = [mp.Process(target=worker, args=(tics[i::n], sec)) for i in range(n)]; [p.start() for p in P]
    while any(p.is_alive() for p in P): time.sleep(20); print(f"t={time.time()-t0:.0f}s files={len(list(OUT.glob('tic*.npz')))}", flush=True)
    print("DOWNLOAD DONE", flush=True)
