"""Download SPOC 2-min light curves from the public AWS mirror of the MAST TESS archive and keep only the columns we use."""
import io, json, time, pathlib, urllib.request, urllib.error, concurrent.futures as cf
import numpy as np

S3 = "https://stpubdata.s3.amazonaws.com/"
COLS = dict(time="TIME", flux="PDCSAP_FLUX", err="PDCSAP_FLUX_ERR", sap="SAP_FLUX", bkg="SAP_BKG", quality="QUALITY",
            ccol="MOM_CENTR1", crow="MOM_CENTR2", pcol="POS_CORR1", prow="POS_CORR2")
HDR = ("TESSMAG", "TEFF", "LOGG", "RADIUS", "MH", "PMRA", "PMDEC", "RA_OBJ", "DEC_OBJ")
HDR1 = ("CROWDSAP", "FLFRCSAP", "CDPP0_5", "CDPP1_0", "CDPP2_0")


def load_index(path):
    return {r["sector"]: r for r in json.loads(pathlib.Path(path).read_text()) if "stamp" in r}


def product_key(tic, sector, index, kind="lc"):
    z, r = f"{int(tic):016d}", index[sector]
    return (f"tess/public/tid/s{sector:04d}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/"
            f"tess{r['stamp']}-s{sector:04d}-{z}-{r['cad']}-s_{kind}.fits")


def fetch(url, tries=4, timeout=90):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "transit-search/1.0"}), timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return None
            time.sleep(1 + 2*k)
        except Exception:
            time.sleep(1 + 2*k)
    raise IOError(f"failed after {tries} tries: {url}")


def read_lc(tic, sector, index):
    """One sector -> dict of arrays + metadata (None if the product does not exist)."""
    from astropy.io import fits
    raw = fetch(S3 + product_key(tic, sector, index))
    if raw is None: return None
    with fits.open(io.BytesIO(raw), memmap=False) as h:
        d = h[1].data
        out = {k: np.asarray(d[c]).astype("f8" if k == "time" else ("i4" if k == "quality" else "f4")) for k, c in COLS.items()}
        meta = {k: (float(h[0].header[k]) if h[0].header.get(k) is not None else np.nan) for k in HDR}
        meta.update({k: (float(h[1].header[k]) if h[1].header.get(k) is not None else np.nan) for k in HDR1})
        meta.update(sector=sector, camera=int(h[0].header["CAMERA"]), ccd=int(h[0].header["CCD"]))
    ok = np.isfinite(out["time"])
    return {k: v[ok] for k, v in out.items()}, meta


def download_star(tic, sectors, index, outdir, pool=None):
    """Fetch all sectors of a star and store them in one compressed file."""
    fn = pathlib.Path(outdir)/f"tic{tic}.npz"
    if fn.exists(): return fn
    own = pool is None
    pool = pool or cf.ThreadPoolExecutor(12)
    res = [r for r in pool.map(lambda s: read_lc(tic, s, index), sectors) if r is not None]
    if own: pool.shutdown()
    arr = {k: np.concatenate([r[0][k] for r in res]) for k in COLS}
    arr["sector"] = np.concatenate([np.full(len(r[0]["time"]), r[1]["sector"], "i2") for r in res])
    tmp = fn.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, meta=json.dumps([r[1] for r in res]), **arr); tmp.rename(fn)
    return fn


def load_star(tic, outdir):
    z = np.load(pathlib.Path(outdir)/f"tic{tic}.npz", allow_pickle=False)
    d = {k: z[k] for k in z.files if k != "meta"}
    return d, json.loads(str(z["meta"]))
