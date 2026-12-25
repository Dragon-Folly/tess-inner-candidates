"""Fast two-level BLS for uniformly binned, gappy, multi-year light curves (TESS: ~27-d sectors spread over years).

Level 1: on a coarse frequency grid (matched to the length of ONE sector) every sector is folded separately into phase bins one cadence wide.
Level 2: for every fine frequency (matched to the full multi-year baseline) the sector profiles are shifted by their phase offset and added.
Within a coarse cell the neglected phase drift inside a sector is < 1/8 of the transit duration, so the result equals a direct BLS to ~1 %,
while the cost per trial period no longer scales with the number of data points. Boxes of 2, 3, 4, 6, 8, 12, 16, 24 cells are built by
repeated vector additions. Statistic: white-noise S/N of the best box, as in `bls.py`; `vet.refine` then recovers T0, duration and depth.
"""
import numpy as np
from numba import njit, prange
from .bls import frequency_grid
from .clean import tdur_max

WIDTHS = np.array([2, 3, 4, 6, 8, 12, 16, 24], np.int64)      # built as 2=1+1, 3=2+1, 4=2+2, 6=3+3, 8=4+4, 12=6+6, 16=8+8, 24=12+12
PAD = 32


@njit(fastmath=True, error_model="numpy")
def _score(r, s, nb):
    x = np.float32(0.0); one = np.float32(1.0); eps = np.float32(1e-12); z = np.float32(0.0)
    for k in range(nb):
        t = min(s[k], z); x = max(x, t*t/(r[k]*(one - r[k]) + eps))
    return x


@njit(fastmath=True, error_model="numpy")
def _grow(a, b, sh, out, m):
    c = b[sh:sh+m]
    for k in range(m): out[k] = a[k] + c[k]


@njit(fastmath=True, error_model="numpy")
def _add(a, b, m):
    for k in range(m): a[k] += b[k]


@njit(parallel=True, fastmath=True, error_model="numpy", cache=True)
def _kernel(n, w, wy, g0, g1, mid, freqs, c0, c1, fc, nbs, jlo, jhi):
    """n: cadence index; g0, g1: slices of each sector; mid: reference cadence of each sector; cells c0..c1 of the fine grid share the coarse frequency fc."""
    snr = np.zeros(len(freqs), np.float32); G = len(g0); u32 = np.uint64(32)
    for q in prange(len(fc)):
        nb = nbs[q]; m = nb + PAD; H = np.zeros((G, 2*nb + PAD), np.float32); Y = np.zeros((G, 2*nb + PAD), np.float32); inc = np.uint32(np.int64(np.round((fc[q] % 1.0)*4294967296.0)) & 0xFFFFFFFF); unb = np.uint64(nb)
        for g in range(G):
            h = H[g]; y = Y[g]; r0 = mid[g]
            for j in range(g0[g], g1[g]):
                k = (np.uint64(np.uint32(np.int64(n[j] - r0)*np.int64(inc)))*unb) >> u32
                h[k] += w[j]; y[k] += wy[j]
            for k in range(nb + PAD): h[nb+k] = h[k]; y[nb+k] = y[k]
        R = np.zeros((9, m), np.float32); S = np.zeros((9, m), np.float32); hi = jhi[q]; lo = jlo[q]
        for i in range(c0[q], c1[q]):
            f = freqs[i]; hw = R[8]; hy = S[8]; hw[:] = 0; hy[:] = 0
            for g in range(G):
                # phase of the sector reference time, relative to the first sector: profile bin b of sector g sits at total phase bin b + shift
                ph = f*(mid[g] - mid[0]); ph -= np.floor(ph); o = nb - int(ph*nb + 0.5)
                if o >= nb: o -= nb
                _add(hw, H[g, o:o+m], m); _add(hy, Y[g, o:o+m], m)
            b = np.float32(0.0)
            _grow(hw, hw, 1, R[0], m - 1); _grow(hy, hy, 1, S[0], m - 1)
            if lo <= 0: b = max(b, _score(R[0], S[0], nb))
            if hi >= 1:
                _grow(R[0], hw, 2, R[1], m - 2); _grow(S[0], hy, 2, S[1], m - 2)
                if lo <= 1: b = max(b, _score(R[1], S[1], nb))
            if hi >= 2:
                _grow(R[0], R[0], 2, R[2], m - 3); _grow(S[0], S[0], 2, S[2], m - 3)
                if lo <= 2: b = max(b, _score(R[2], S[2], nb))
            for j in range(3, hi + 1):
                d = WIDTHS[j]//2; e = m - WIDTHS[j] + 1
                _grow(R[j-2], R[j-2], d, R[j], e); _grow(S[j-2], S[j-2], d, S[j], e)
                if lo <= j: b = max(b, _score(R[j], S[j], nb))
            snr[i] = np.sqrt(b)
    return snr


def fastbls(lc, rho, pmin=0.25, pmax=16.0, oversample=1.1, dmin=0.4, dmax=1.05, keep=None, flux=None, pswitch=1.5, oversample_sector=2.0):
    """`lc` must be on a fine grid (e.g. 6 min); it is used as is for P < pswitch and rebinned x2 above. Returns period, freq, snr, baseline."""
    n, y, sig, sec = lc["n"], (lc["f"] if flux is None else flux), lc["sig"], lc["sector"]
    if keep is not None: n, y, sig, sec = n[keep], y[keep], sig[keep], sec[keep]
    w = 1/sig**2; y = y - np.sum(w*y)/w.sum(); W = w.sum(); b0 = lc["binsize"]; base = (n.max() - n.min())*b0
    freqs = np.sort(frequency_grid(pmin, pmax, base, rho, oversample)); P, S = [], []; w = w/W; wy = w*y*np.sqrt(W)      # sum(w) = 1, S/N = |sum wy| / sqrt(r (1 - r))
    for f, m in ((freqs[freqs < 1/pswitch], 2), (freqs[freqs >= 1/pswitch], 1)):
        if not len(f): continue
        if m == 2: u, i0, inv = np.unique(n//2, return_index=True, return_inverse=True); nn, ww, wwy, ss = u, np.bincount(inv, w), np.bincount(inv, wy), sec[i0]
        else: nn, ww, wwy, ss = n, w, wy, sec
        b = b0*m; g0 = np.r_[0, np.nonzero(np.diff(ss))[0] + 1]; g1 = np.r_[g0[1:], len(ss)]; mid = np.array([(nn[i] + nn[j-1])//2 for i, j in zip(g0, g1)]); span = max(nn[j-1] - nn[i] for i, j in zip(g0, g1))*b
        # coarse cells: df_c = q / (oversample_sector * sector length)
        q = tdur_max(1/f, rho)*f; lab = np.cumsum(np.r_[0, np.diff(f)*oversample_sector*span/q[1:]]).astype(np.int64); c0 = np.r_[0, np.nonzero(np.diff(lab))[0] + 1]; c1 = np.r_[c0[1:], len(f)]; fc = 0.5*(f[c0] + f[c1-1]); dc = tdur_max(1/fc, rho)/b
        jl = np.clip(np.searchsorted(WIDTHS, dmin*dc, side="right") - 1, 0, 7); jh = np.maximum(np.clip(np.searchsorted(WIDTHS, dmax*dc, side="left"), 1, 7), jl)
        s = _kernel(nn.astype(np.int64), ww.astype(np.float32), wwy.astype(np.float32), g0, g1, mid.astype(np.int64), f*b, c0, c1, fc*b, np.maximum(np.round(1/fc/b), 8).astype(np.int64), jl, jh); P.append(1/f); S.append(s.astype("f8"))
    P, S = np.concatenate(P), np.concatenate(S); return dict(period=P, freq=1/P, snr=S, baseline=base)
