"""Pixel-level vetting: difference images from SPOC target pixel files, PRF source localisation, and a hypothesis test against every Gaia neighbour."""
import numpy as np, pathlib
from astropy.io import fits
from astropy.wcs import WCS
from . import io
from .vet import phase_offset


def load_tpf(tic, sector, index, cache):
    fn = pathlib.Path(cache)/f"tic{tic}_s{sector:04d}_tp.fits"
    if not fn.exists():
        b = io.fetch(io.S3 + io.product_key(tic, sector, index, "tp"), timeout=300)
        if b is None: return None
        fn.write_bytes(b)
    with fits.open(fn, memmap=False) as h:
        d = h[1].data; q = (d["QUALITY"] == 0) & np.isfinite(d["TIME"]); H = h[1].header
        return dict(time=np.asarray(d["TIME"][q], "f8"), flux=np.asarray(d["FLUX"][q], "f4"), pos=np.c_[d["POS_CORR1"][q], d["POS_CORR2"][q]].astype("f8"), bkg=np.nanmedian(np.asarray(d["FLUX_BKG"][q], "f8"), axis=(1, 2)), ap=np.asarray(h[2].data), wcs=WCS(h[2].header), sector=sector, cam=int(h[0].header["CAMERA"]), ccd=int(h[0].header["CCD"]),
                    col0=int(H.get("1CRV5P", H.get("1CRV4P", 0))), row0=int(H.get("2CRV5P", H.get("2CRV4P", 0))))


def difference_image(tp, P, t0, dur, inner=0.4, gap=0.75, wing=1.5, min_in=5, veto=None):
    """Mean out-of-transit minus in-transit image and its per-pixel uncertainty, averaged over all transits with data. `veto`: list of (P, t0, dur) of other signals to avoid."""
    t, F = tp["time"], tp["flux"]
    if veto:
        ok = np.ones(len(t), bool)
        for p, z, u in veto: ok &= np.abs(phase_offset(t, p, z)[0]) > 0.6*u
        t, F = t[ok], F[ok]
    dt, e = phase_offset(t, P, t0); a = np.abs(dt); D, V, O = [], [], []
    for ep in np.unique(e[a < dur]):
        i = (e == ep) & (a < inner*dur); o = (e == ep) & (a > gap*dur) & (a < (gap + wing)*dur)
        if i.sum() < min_in or (o & (dt < 0)).sum() < min_in or (o & (dt > 0)).sum() < min_in: continue
        # remove the local linear trend of every pixel, measured out of transit
        x = dt[o]; A = np.c_[np.ones(o.sum()), x]; Y = F[o].reshape(o.sum(), -1).astype("f8"); c, *_ = np.linalg.lstsq(A, Y, rcond=None); res = Y - A @ c
        D.append((c[0] + c[1]*dt[i].mean()) - F[i].reshape(i.sum(), -1).mean(0)); V.append(res.var(0, ddof=2)*(1/i.sum() + 1/o.sum())); O.append(c[0])
    if not D: return None
    D, V, O = map(np.array, (D, V, O)); sh = F.shape[1:]; w = 1/np.nanmedian(np.where(V > 0, V, np.nan), axis=1)   # one weight per transit, common to all pixels, so that the image is a proper mean
    w = w/w.sum(); return dict(diff=(w @ D).reshape(sh), err=np.sqrt(w**2 @ V).reshape(sh), oot=O.mean(0).reshape(sh), n=len(D))


class Prf:
    """TESS PRF at the target position (Bell & Higgins TESS_PRF), cached on disk."""
    def __init__(self, tp, cache):
        import PRF, pickle
        ny, nx = tp["flux"].shape[1:]; fn = pathlib.Path(cache)/f"prf_{tp['cam']}{tp['ccd']}_{'a' if tp['sector'] < 4 else 'b'}_{tp['col0']}_{tp['row0']}.npy"
        if fn.exists(): self.p = PRF.TESS_PRF.__new__(PRF.TESS_PRF); self.p.reshaped = np.load(fn)
        else: self.p = PRF.TESS_PRF(tp["cam"], tp["ccd"], tp["sector"], tp["col0"] + nx/2, tp["row0"] + ny/2); np.save(fn, self.p.reshaped)
        self.shape = (ny, nx)
    def __call__(self, x, y): return self.p.locate(float(x), float(y), self.shape)


def star_pixels(tp, gaia, ra_col="ra", dec_col="dec", epoch=2016.0):
    """Pixel positions of catalogue stars, propagated to the mean time of the sector (missing proper motions = 0)."""
    dt = 2000.0 + (tp["time"].mean() + 2457000 - 2451545.0)/365.25 - epoch; pmr, pmd = (np.nan_to_num(gaia[c].to_numpy("f8")) for c in ("pmra", "pmdec"))
    d = gaia[dec_col].to_numpy("f8"); r = gaia[ra_col].to_numpy("f8") + pmr/3.6e6/np.cos(np.radians(d))*dt; d = d + pmd/3.6e6*dt; return tp["wcs"].all_world2pix(r, d, 0)


def fit_scene(oot, prf, x, y, mask=None, half=0.6, n=3):
    """Fit all stars (free fluxes) + constant background with a common offset (dx, dy); returns the offset and the model image."""
    y_ = oot.ravel(); g = np.isfinite(y_) if mask is None else (np.isfinite(y_) & mask.ravel()); w = 1/np.sqrt(np.clip(oot, np.nanpercentile(oot, 5), None) + 50).ravel(); from scipy.optimize import minimize, nnls
    def solve(dx, dy):
        A = np.c_[np.array([prf(a + dx, b + dy).ravel() for a, b in zip(x, y)]).T, np.ones(len(y_)), -np.ones(len(y_))]; c, r = nnls(A[g]*w[g, None], y_[g]*w[g]); return c, r, A
    r = minimize(lambda p: solve(*p)[1], [0.0, 0.0], method="Nelder-Mead", options=dict(xatol=0.003, fatol=1e-3, initial_simplex=[[0, 0], [0.15, 0], [0, 0.15]])); c, res, A = solve(*r.x); return dict(dx=r.x[0], dy=r.x[1], flux=c[:-2], bkg=c[-2] - c[-1], model=(A @ c).reshape(oot.shape), resid=res)


def fit_sources(D, E, prf, xy):
    """chi**2 of `amplitude * PRF(x, y) + constant` for every trial position."""
    w = 1/E.ravel()**2; g = np.isfinite(w) & np.isfinite(D.ravel()) & (w > 0); y = D.ravel()[g]; w = w[g]; out = []
    for x_, y_ in xy:
        A = np.c_[prf(x_, y_).ravel()[g], np.ones(g.sum())]
        if A[:, 0].max() <= 0: out.append((np.sum(w*(y - np.sum(w*y)/w.sum())**2), 0.0, np.inf)); continue
        C = np.linalg.inv((A.T*w) @ A); c = C @ ((A.T*w) @ y); out.append((float(np.sum(w*(y - A @ c)**2)), float(c[0]), float(C[0, 0]**0.5)))
    return np.array(out), int(g.sum())


def transit_template(t, P, t0, dur, ingress=0.12):
    """Trapezoid of unit depth (0 outside, 1 inside); `ingress` = ingress time / duration."""
    a = np.abs(phase_offset(t, P, t0)[0]); return np.clip((dur/2*(1 + ingress) - a)/(ingress*dur), 0, 1)


class PixelRegression:
    """Linear model of every pixel time series: transit template(s) + pointing (linear and quadratic) + sky + cubic B-splines, separately for every gap-free segment.
    The design matrix is common to all pixels, so the depth image for any trial template needs one small solve."""
    def __init__(self, tp, knots=1.0, bin_min=10.0, gap=0.25, trim=0.03, others=(), clip=5.0):
        from scipy.interpolate import BSpline
        t, F, X, sky = tp["time"], tp["flux"].reshape(len(tp["time"]), -1).astype("f8"), tp["pos"], tp["bkg"]; g = np.isfinite(X).all(1) & np.isfinite(sky) & (np.isfinite(F).sum(1) > 0.5*F.shape[1]); t, F, X, sky = t[g], F[g], X[g], sky[g]; self.good = np.isfinite(F).all(0); F = np.where(np.isfinite(F), F, 0)
        n = np.floor((t - t[0])/(bin_min/1440)).astype(int); u, inv, c = np.unique(n, return_inverse=True, return_counts=True); avg = lambda y: np.array([np.bincount(inv, v)/c for v in y.T]).T if y.ndim > 1 else np.bincount(inv, y)/c
        t, F, X, sky = avg(t), avg(F), avg(X), avg(sky); ok = c >= 0.5*np.median(c); t, F, X, sky = t[ok], F[ok], X[ok], sky[ok]; L = 6; jump = np.array([0.0 if k < L or k > len(t) - L else np.abs(np.median(X[k:k+L], 0) - np.median(X[k-L:k], 0)).max() for k in range(len(t))])
        jc = [k for k in np.nonzero(jump > 0.012)[0] if jump[k] == jump[max(k-L, 0):k+L+1].max()]; cut = np.unique(np.r_[0, np.nonzero(np.diff(t) > gap)[0] + 1, jc, len(t)]).astype(int); keep = np.zeros(len(t), bool); seg = np.zeros(len(t), int)
        for k, (a, b) in enumerate(zip(cut[:-1], cut[1:])): keep[a:b] = (t[a:b] > t[a] + trim) & (t[a:b] < t[b-1] - trim) & (t[b-1] - t[a] > 1.0); seg[a:b] = k
        self.t, self.F, X, sky, seg = t[keep], F[keep], X[keep], sky[keep], seg[keep]; self.seg = seg; self.shape = tp["flux"].shape[1:]; B = []
        for k in np.unique(seg):
            i = seg == k; x = X[i] - X[i].mean(0); a, b = self.t[i].min(), self.t[i].max(); m = max(int(round((b - a)/knots)), 1); kn = np.r_[[a]*3, np.linspace(a, b, m + 1), [b]*3]; S = np.nan_to_num(BSpline.design_matrix(np.clip(self.t[i], a, b - 1e-9), kn, 3).toarray())
            for col in np.c_[S, x, x[:, :1]**2, x[:, 1:]**2, x[:, :1]*x[:, 1:], sky[i] - sky[i].mean()].T: z = np.zeros(len(self.t)); z[i] = col; B.append(z)
        for q in others: B.append(transit_template(self.t, *q))
        self.B = np.array(B).T; self.B = self.B[:, np.abs(self.B).max(0) > 0]; self.w = np.ones(len(self.t))
        r = self._resid(self.F.sum(1)); s = 1.4826*np.median(np.abs(r)); self.w = (np.abs(r) < clip*s).astype(float); self._prep()
    def _resid(self, y): c, *_ = np.linalg.lstsq(self.B*self.w[:, None], y*self.w, rcond=None); return y - self.B @ c
    def _prep(self): self.Q, _ = np.linalg.qr(self.B*self.w[:, None]); Fw = self.F*self.w[:, None]; self.R = Fw - self.Q @ (self.Q.T @ Fw)
    def depth(self, P, t0, dur, ingress=0.12, side=0.5, reach=1.5, info=False):
        """Depth image (positive = flux lost in transit, e-/s) and its weight for a transit template.
        An event counts only if the same segment (no gap, no pointing jump) holds at least `side` durations of data on both sides within `reach` durations; other events are fitted separately and ignored."""
        x = transit_template(self.t, P, t0, dur, ingress); dt, e = phase_offset(self.t, P, t0); bin_ = np.median(np.diff(self.t)); need = side*dur/bin_; Z = [np.zeros(len(self.t))]; used = []
        for k in np.unique(e[x > 0]):
            i = (e == k) & (x > 0); s = np.bincount(self.seg[i]).argmax(); o = (e == k) & (self.seg == s) & (self.w > 0) & (np.abs(dt) > 0.6*dur) & (np.abs(dt) < (0.6 + reach)*dur)
            if (o & (dt < 0)).sum() >= need and (o & (dt > 0)).sum() >= need and (i & (np.abs(dt) < dur/2)).sum() >= 0.6*dur/bin_: Z[0] = Z[0] + np.where(i, x, 0); used.append(int(k))
            else: Z.append(np.where(i, x, 0))
        if not used: return (None, 0.0, used) if info else (None, 0.0)
        Z = np.array(Z).T*self.w[:, None]; Z = Z - self.Q @ (self.Q.T @ Z); z = Z[:, 0]
        if Z.shape[1] > 1: q, _ = np.linalg.qr(Z[:, 1:]); z = z - q @ (q.T @ z)
        n = float(z @ z); D = (-(z @ self.R)/n).reshape(self.shape) if n > 3 else None; return (D, n, used) if info else (D, n)
