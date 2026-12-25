"""Stellar parameters (TESSMAG, TEFF, RADIUS, LOGG...) of every 2-min target of the newest sectors, read from the first FITS blocks (HTTP range requests, keep-alive)."""
import sys, time, pathlib, http.client, threading, queue, multiprocessing as mp, pandas as pd
from transitsearch import io
CAT = pathlib.Path(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); idx = io.load_index(CAT/"sector_index.json"); HOST = "stpubdata.s3.amazonaws.com"
KEYS = {"TESSMAG": "Tmag", "TEFF": "Teff", "RADIUS": "rad", "LOGG": "logg", "RA_OBJ": "ra", "DEC_OBJ": "dec", "PMRA": "pmra", "PMDEC": "pmdec", "MH": "mh"}
def worker(jobs, out, nthr=48):
    q = queue.Queue(); [q.put(j) for j in jobs]; res = []; lock = threading.Lock()
    def th():
        c = http.client.HTTPSConnection(HOST, timeout=30); loc = []
        while True:
            try: t, s = q.get_nowait()
            except queue.Empty: break
            for k in range(4):
                try:
                    c.request("GET", "/" + io.product_key(t, s, idx), headers={"Range": "bytes=0-5759", "User-Agent": "transit-search/1.0"}); r = c.getresponse(); b = r.read()
                    if r.status in (403, 404): break
                    h = b.decode("latin1"); d = {"ID": t, "s0": s}
                    for i in range(0, len(h), 80):
                        n = h[i:i+8].strip()
                        if n in KEYS:
                            try: d[KEYS[n]] = float(h[i+10:i+30].split("/")[0])
                            except ValueError: pass
                    loc.append(d); break
                except Exception: c.close(); c = http.client.HTTPSConnection(HOST, timeout=30)
        with lock: res.extend(loc)
    T = [threading.Thread(target=th) for _ in range(nthr)]; [x.start() for x in T]; [x.join() for x in T]; out.put(res)
if __name__ == "__main__":
    first = {}
    for s in range(lo, hi + 1):
        for x in set(int(v) for v in (CAT/"curl"/f"S{s}.txt").read_text().split()): first.setdefault(x, s)
    jobs = sorted(first.items()); print("unique targets", len(jobs)); t0 = time.time(); np_ = 6; out = mp.Queue(); P = [mp.Process(target=worker, args=(jobs[i::np_], out)) for i in range(np_)]
    [p.start() for p in P]; R = sum((out.get() for _ in P), []); [p.join() for p in P]
    d = pd.DataFrame(R); d.to_parquet(CAT/f"headers_S{lo}_S{hi}.parquet"); print(f"{len(d)} headers in {time.time()-t0:.0f}s"); m = (d.Teff < 4100) & (d.Tmag < 12.6) & ~(d.rad > 0.68); print("bright cool dwarfs:", m.sum())
