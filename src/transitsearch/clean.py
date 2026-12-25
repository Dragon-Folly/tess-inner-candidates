"""Cleaning, binning and detrending."""
import numpy as np
from wotan import flatten

RHOSUN_DAYS = 13.0/24          # duration of a central transit at P = 1 yr for rho = rho_sun


def tdur_max(period, rho):
    """Maximum (central, circular) transit duration in days for stellar density `rho` in solar units."""
    return RHOSUN_DAYS*(np.asarray(period)/365.25)**(1/3)*rho**(-1/3)


def mad_std(x):
    x = x[np.isfinite(x)]
    return 1.4826*np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def clip_up(t, f, nsig=4.0, width=15):
    """Mask upward outliers only (flares, cosmic rays): > nsig above a running median, plus the two cadences after each."""
    from scipy.ndimage import median_filter
    r = f - median_filter(f, size=width, mode="nearest"); s = mad_std(r)
    bad = r > nsig*s
    for k in (1, 2): bad |= np.roll(bad & (r > 0), k) & (r > 1.5*s)
    return ~bad


def trim_edges(t, f, sig, binsize, gap=0.25, always=0.08, limit=1.2, nsig=3.5, hours=1.0):
    """Mask orbit-edge ramps: at both ends of every gap-free segment drop `always` days, then keep dropping while the 1-h mean stays > nsig from zero (at most `limit` days)."""
    ok = np.ones(len(t), bool); L = max(int(round(hours/24/binsize)), 1); cut = np.nonzero(np.diff(t) > gap)[0] + 1
    for a, b in zip(np.r_[0, cut], np.r_[cut, len(t)]):
        i = np.arange(a, b)
        for k in (i, i[::-1]):                      # from the start, then from the end
            x = np.abs(t[k] - t[k[0]]); ok[k[x < always]] = False; j = int(np.sum(x < always)); y = (f[k] - 1)/sig[k]
            while j + L <= len(k) and x[j] < limit and abs(np.mean(y[j:j+L]))*np.sqrt(L) > nsig: ok[k[j:j+L]] = False; j += L
    return ok


def prepare(d, binsize=10/1440., window=1.0, min_frac=0.5, qmask=None, edge=0.0, mask=None, trim=False):
    """Clean every sector, average to a uniform BJD grid of `binsize`, and flatten with a biweight filter.

    Quality: only cadences with QUALITY == 0 are kept (strict). Upward outliers are clipped, dips are never clipped.
    `mask` (callable: time -> bool, True = in transit) protects known signals from the detrending.
    Returns dict with t, f (flattened), raw (normalised, binned), trend, sig (robust per-sector scatter), sector, n (grid index).
    """
    out = {k: [] for k in ("t", "f", "raw", "trend", "sig", "sector", "n")}
    T0 = np.floor(d["time"].min()); un = []
    for s in np.unique(d["sector"]):
        i = (d["sector"] == s) & np.isfinite(d["flux"]) & np.isfinite(d["time"])
        i &= (d["quality"] == 0) if qmask is None else ((d["quality"] & qmask) == 0)
        if i.sum() < 1000: continue
        t, f = d["time"][i], d["flux"][i].astype("f8"); med = np.median(f)
        if not med > 0: continue
        f = f/med; keep = clip_up(t, f); t, f = t[keep], f[keep]
        n = np.floor((t - T0)/binsize).astype(np.int64); u, inv, cnt = np.unique(n, return_inverse=True, return_counts=True)
        exp = binsize/np.median(np.diff(t)); ok = cnt >= min_frac*exp
        fb = np.bincount(inv, f)/cnt; u, fb = u[ok], fb[ok]; tb = T0 + (u + 0.5)*binsize
        if len(tb) < 300: continue
        kw = {}
        if mask is not None: kw["mask"] = mask(tb)
        fl, tr = flatten(tb, fb, method="biweight", window_length=window, break_tolerance=0.3, edge_cutoff=edge, return_trend=True, **kw)
        ok = np.isfinite(fl)
        sg = mad_std(fl[ok])
        for k, v in zip(out, (tb[ok], fl[ok], fb[ok], tr[ok], np.full(ok.sum(), sg), np.full(ok.sum(), s), u[ok])): out[k].append(v)
    out = {k: np.concatenate(v) for k, v in out.items()}
    # clip remaining isolated positive outliers in the binned, flattened light curve
    ok = out["f"] - 1 < 4*out["sig"]
    if trim: ok &= trim_edges(out["t"], out["f"], out["sig"], binsize)
    out = {k: v[ok] for k, v in out.items()}; out["binsize"] = binsize; out["T0"] = T0
    return out
