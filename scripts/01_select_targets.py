"""Rank TOI hosts by a-priori sensitivity to small planets using ONLY catalogue values and data volume (no light curves).
Metric: expected S/N of a hypothetical 2 R_earth planet on a 15-d orbit."""
import sys, json, re, pathlib, urllib.request, concurrent.futures as cf
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
CAT = pathlib.Path(sys.argv[1]); S3 = "https://stpubdata.s3.amazonaws.com/"
idx = {r["sector"]: r for r in json.loads((CAT/"sector_index.json").read_text())}
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "transit-search/1.0"}), timeout=60) as r: return r.read()
# complete the sector index: some sectors need a longer listing before the first 2-min file appears
for s in range(1, 110):
    if "stamp" in idx[s]: continue
    tok = None
    for _ in range(30):
        q = f"{S3}?list-type=2&max-keys=1000&prefix=tess/public/tid/s{s:04d}/" + (f"&start-after={tok}" if tok else "")
        txt = get(q).decode(); m = re.findall(r"tess(\d+)-s(\d{4})-(\d{16})-(\d{4})-s_lc\.fits", txt); keys = re.findall(r"<Key>([^<]+)</Key>", txt)
        if m: idx[s].update(stamp=m[0][0], cad=m[0][3]); break
        if not keys: break
        tok = keys[-1]
(CAT/"sector_index.json").write_text(json.dumps(list(idx.values()), indent=0))
print("sectors still without 2-min files:", [s for s in range(1, 110) if "stamp" not in idx[s]])
t = pd.read_csv(CAT/"toi.csv")
c = SkyCoord(t.ra.values*u.deg, t.dec.values*u.deg); t["beta"] = c.barycentrictrueecliptic.lat.deg
ok = t.tfopwg_disp.isin(["PC", "CP", "KP", "APC"]) & (t.st_tmag < 12) & t.st_rad.between(0.1, 1.2) & (t.beta.abs() > 62)
h = t[ok].sort_values("toi").groupby("tid").agg(toi=("toi", "first"), n_toi=("toi", "size"), disp=("tfopwg_disp", lambda x: "/".join(x)), tmag=("st_tmag", "first"),
      rad=("st_rad", "first"), teff=("st_teff", "first"), logg=("st_logg", "first"), dist=("st_dist", "first"), ra=("ra", "first"), dec=("dec", "first"), beta=("beta", "first"),
      periods=("pl_orbper", lambda x: "/".join(f"{v:.3f}" for v in x))).reset_index()
print("pre-selected hosts:", len(h))
def key(tic, s):
    z = f"{tic:016d}"; r = idx[s]
    return f"tess/public/tid/s{s:04d}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/tess{r['stamp']}-s{s:04d}-{z}-{r['cad']}-s_lc.fits"
def exists(a):
    tic, s = a
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(S3+key(tic, s), method="HEAD"), timeout=20): return True
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return False
        except Exception: pass
    return None
import urllib.error
secs = [s for s in range(1, 110) if "stamp" in idx[s]]
# northern stars are only observed in northern sectors etc.; test all sectors, it is cheap
jobs = [(int(tic), s) for tic in h.tid for s in secs]
with cf.ThreadPoolExecutor(96) as ex: res = list(ex.map(exists, jobs, chunksize=1))
print("requests", len(jobs), "undetermined", sum(r is None for r in res))
d = pd.DataFrame(jobs, columns=["tid", "s"]); d["ok"] = [bool(r) for r in res]
g = d[d.ok].groupby("tid").s.apply(list); h["sectors"] = h.tid.map(g).apply(lambda x: x if isinstance(x, list) else []); h["n_sec"] = h.sectors.str.len()
# expected S/N : photon+sky noise model (69 cm^2 effective area, 4.03e6 ph/s/cm^2 at T=0) + 30 ppm floor in 1 h
F = 4.03e6*69*10**(-0.4*h.tmag); sig1h = 1e6*np.sqrt((F + 2000)*3600)/(F*3600); sig1h = np.hypot(sig1h, 30)
rho = 10**h.logg/2.7542e4/h.rad; rho = rho.where(rho.between(0.2, 40), h.rad**-1.7)     # solar units
P = 15.; dur = 13*(P/365.25)**(1/3)*rho**(-1/3)*0.85; dep = (2.0/109.1/h.rad)**2*1e6
h["snr2re"] = dep/sig1h*np.sqrt(dur)*np.sqrt(h.n_sec*24.5/P); h["sig1h"] = sig1h; h["rho"] = rho
h = h.sort_values("snr2re", ascending=False)
h.assign(sectors=h.sectors.apply(lambda x: " ".join(map(str, x)))).to_csv(CAT/"hosts_ranked.csv", index=False)
print("hosts with >=12 sectors:", (h.n_sec >= 12).sum())
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 100)
print(h[h.n_sec >= 12][["tid", "toi", "n_toi", "disp", "tmag", "rad", "teff", "n_sec", "sig1h", "snr2re", "periods"]].head(70).round(2).to_string(index=False))
