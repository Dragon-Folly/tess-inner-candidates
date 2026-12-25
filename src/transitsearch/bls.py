"""Box least squares on a uniform cadence grid with integer phase arithmetic (fast for multi-year baselines).

For every trial frequency the data are folded into phase bins of width ~ (max duration)/`res`; for each trial duration the
inverse-variance weighted depth and its white-noise S/N,   SNR = |S| / sqrt(R (1 - R/W)),   S = sum(w y), R = sum(w), are evaluated.
S/N**2 equals the chi**2 improvement of the box model (Kovacs et al. 2002).
"""
import numpy as np
from numba import njit, prange
from .clean import tdur_max


def frequency_grid(pmin, pmax, baseline, rho, oversample=1.5):
    """Optimal (Ofir 2014) sampling: df = q(f) / (oversample * baseline), with q the maximum transit duty cycle."""
    q1 = float(tdur_max(1.0, rho))                      # q(f) = q1 * f**(2/3)
    a = q1/(3*oversample*baseline); x0, x1 = pmax**(-1/3), pmin**(-1/3)
    n = int(np.ceil((x1 - x0)/a)) + 1
    return (x0 + a*np.arange(n))**3


@njit(parallel=True, fastmath=True, cache=True)
def _bls(n, wy, w, freqs, q, binsize, res, W, dmin, dmax):
    nf = len(freqs); N = len(n)
    best = np.zeros(nf, np.float32); bph = np.zeros(nf, np.float32); bq = np.zeros(nf, np.float32); bdep = np.zeros(nf, np.float32)
    for i in prange(nf):
        f = freqs[i]; nb = max(int(res/q[i]), 12); inc = np.uint32(np.int64(np.round((f*binsize % 1.0)*4294967296.0)) & 0xFFFFFFFF)
        # four interleaved histograms avoid store-to-load stalls when consecutive cadences share a phase bin
        h = np.zeros((4, nb, 2), np.float64); unb = np.uint64(nb); s32 = np.uint64(32)
        for j in range(0, N - N % 4, 4):
            a = (np.uint64(np.uint32(n[j]*inc))*unb) >> s32; b0 = (np.uint64(np.uint32(n[j+1]*inc))*unb) >> s32
            c = (np.uint64(np.uint32(n[j+2]*inc))*unb) >> s32; d = (np.uint64(np.uint32(n[j+3]*inc))*unb) >> s32
            h[0, a, 0] += w[j]; h[0, a, 1] += wy[j]; h[1, b0, 0] += w[j+1]; h[1, b0, 1] += wy[j+1]
            h[2, c, 0] += w[j+2]; h[2, c, 1] += wy[j+2]; h[3, d, 0] += w[j+3]; h[3, d, 1] += wy[j+3]
        for j in range(N - N % 4, N):
            a = (np.uint64(np.uint32(n[j]*inc))*unb) >> s32; h[0, a, 0] += w[j]; h[0, a, 1] += wy[j]
        hw = np.zeros(2*nb, np.float64); hy = np.zeros(2*nb, np.float64)
        for k in range(nb):
            hw[k] = h[0, k, 0] + h[1, k, 0] + h[2, k, 0] + h[3, k, 0]; hy[k] = h[0, k, 1] + h[1, k, 1] + h[2, k, 1] + h[3, k, 1]
            hw[nb+k] = hw[k]; hy[nb+k] = hy[k]
        lo = max(int(np.floor(dmin*res)), 1); hi = max(int(np.ceil(dmax*res)), lo + 1)
        b = 0.0
        for L in range(lo, hi + 1):
            if L >= nb//2: break
            r = 0.0; s = 0.0
            for k in range(L): r += hw[k]; s += hy[k]
            for k in range(nb):
                if s < 0 and r > 0 and r < 0.5*W:
                    p = s*s/(r*(1 - r/W))
                    if p > b: b = p; bph[i] = (k + 0.5*L)/nb % 1.0; bq[i] = L/nb; bdep[i] = -s/r
                r += hw[k+L] - hw[k]; s += hy[k+L] - hy[k]
        best[i] = np.sqrt(b)
    return best, bph, bq, bdep


def _coarsen(n, w, wy):
    u, inv = np.unique(n//2, return_inverse=True)
    return u, np.bincount(inv, w), np.bincount(inv, wy)


def bls(lc, rho, pmin=0.5, pmax=40.0, oversample=1.3, res=5, dmin=0.4, dmax=1.1, keep=None, flux=None, freqs=None, pcoarse=3.0):
    """Run the search. Returns dict: period, snr (white), t0, dur [d], depth. Trial durations span dmin..dmax x the central-transit value.
    For P > `pcoarse` days the time bins are doubled (transits are > 2.5 h long there for solar density), which halves the cost."""
    n, y, sig = lc["n"], (lc["f"] if flux is None else flux), lc["sig"]
    if keep is not None: n, y, sig = n[keep], y[keep], sig[keep]
    w = 1/sig**2; y = y - np.sum(w*y)/w.sum(); b = lc["binsize"]; base = (n.max() - n.min())*b
    if freqs is None: freqs = frequency_grid(pmin, pmax, base, rho, oversample)
    freqs = np.sort(freqs); q = np.minimum(tdur_max(1/freqs, rho)*freqs, 0.25); W = w.sum()
    m = np.searchsorted(freqs, 1/pcoarse) if len(freqs) > 5000 else 0
    parts = []
    if m > 0:
        nc, wc, wyc = _coarsen(n, w, w*y); parts.append((_bls(nc.astype(np.uint32), wyc, wc, freqs[:m], q[:m], 2*b, float(res), W, dmin, dmax), 2*b))
    if m < len(freqs): parts.append((_bls(n.astype(np.uint32), w*y, w, freqs[m:], q[m:], b, float(res), W, dmin, dmax), b))
    P = 1/freqs; snr, ph, qq, dep = (np.concatenate([p[0][k] for p in parts]).astype("f8") for k in range(4))
    off = np.concatenate([np.full(len(p[0][0]), 0.5*p[1]) for p in parts])
    return dict(period=P, freq=freqs, snr=snr, t0=lc["T0"] + off + ph*P, dur=qq*P, depth=dep, baseline=base)


def sde(res, width=0.25):
    """Signal detection efficiency: S/N spectrum with its slowly varying floor removed, in units of its local scatter (log-period windows)."""
    lp = np.log(res["period"]); order = np.argsort(lp); s = res["snr"][order]; l = lp[order]
    edges = np.arange(l[0], l[-1] + width/2, width/2); cen, med, mad = [], [], []
    for a in edges:
        i, j = np.searchsorted(l, (a - width/2, a + width/2))
        if j - i < 200: continue
        x = s[i:j]; m = np.median(x); cen.append(a); med.append(m); mad.append(1.4826*np.median(np.abs(x - m)))
    if len(cen) < 4:                                # short baselines have too few trial periods per window: use windows of equal count instead
        k = max(min(len(l)//4, 200), 25); cen, med, mad = [], [], []
        for a in range(0, max(len(l) - k, 0) + 1, max(k//2, 1)):
            x = s[a:a+k]; m = np.median(x); cen.append(l[a:a+k].mean()); med.append(m); mad.append(1.4826*np.median(np.abs(x - m)))
    m, d = np.interp(l, cen, med), np.interp(l, cen, mad); out = np.empty_like(s); out[order] = (s - m)/d
    return out
