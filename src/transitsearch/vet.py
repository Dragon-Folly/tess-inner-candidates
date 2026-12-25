"""Signal refinement and false-positive diagnostics that work on the binned, flattened light curve."""
import numpy as np
from scipy import stats
from . import bls as B
from .clean import tdur_max, mad_std


def phase_offset(t, P, t0):
    """Time from the nearest transit centre, and the epoch number."""
    e = np.round((t - t0)/P); return t - t0 - e*P, e.astype(int)


def refine(lc, rho, P, keep=None, flux=None, span=2.5, fine=8):
    """Re-run BLS on a fine frequency grid around P, with 3x finer phase and duration resolution."""
    n = lc["n"] if keep is None else lc["n"][keep]; base = (n.max() - n.min())*lc["binsize"]
    df = float(tdur_max(P, rho)/P)/base; f = 1/P + np.arange(-span, span + 1e-9, 1/fine)*df
    r = B.bls(lc, rho, keep=keep, flux=flux, freqs=f, res=15, dmin=0.25, dmax=1.3, pcoarse=1e9); k = int(np.argmax(r["snr"]))
    return {a: float(r[a][k]) for a in ("period", "t0", "dur", "depth", "snr")}


def phase_scan(t, f, w, P, t0, dur, step=0.25):
    """S/N of a box of width `dur` at every orbital phase (white noise). Phase 0 = the candidate."""
    ph = ((t - t0)/P) % 1.0; nb = max(int(round(P/(dur*step))), 8); k = np.minimum((ph*nb).astype(int), nb - 1); L = max(int(round(1/step)), 1)
    y = f - np.sum(w*f)/w.sum(); hw = np.bincount(k, w, nb); hy = np.bincount(k, w*y, nb)
    cw = np.cumsum(np.r_[0, hw, hw]); cy = np.cumsum(np.r_[0, hy, hy]); i = np.arange(nb)
    r, s = cw[i+L] - cw[i], cy[i+L] - cy[i]; W = w.sum()
    with np.errstate(all="ignore"): snr = np.where(r > 0, -s/np.sqrt(r*(1 - r/W)), 0.0); dep = np.where(r > 0, -s/r, 0.0)
    c = ((i + 0.5*L)/nb) % 1.0
    return c, snr, dep


def uniqueness(t, f, w, P, t0, dur):
    """Model-shift style test: compare the primary dip with the deepest other dips and the strongest brightening at the same period."""
    c, s, d = phase_scan(t, f, w, P, t0, dur); q = dur/P; dist = np.minimum(c, 1 - c); pri = s[dist < 0.5*q + 1e-9].max() if np.any(dist < 0.5*q + 1e-9) else s.max()
    away = dist > 1.5*q
    if away.sum() < 6: return dict(pri=pri, fred=1.0, sec=np.nan, sec_phase=np.nan, ter=np.nan, pos=np.nan)
    fred = max(1.0, mad_std(s[away])); j = np.argmax(np.where(away, s, -np.inf)); ds = np.abs(c - c[j]); ds = np.minimum(ds, 1 - ds)
    a2 = away & (ds > 1.5*q)
    return dict(pri=float(pri), fred=float(fred), sec=float(s[j]), sec_phase=float(c[j]), sec_depth=float(d[j]), ter=float(s[a2].max()) if a2.any() else np.nan, pos=float((-s[away]).max()))


def events(t, f, sig, P, t0, dur, binsize, beta=1.0, cov=0.6, wing=1.5):
    """Depth of every individual transit relative to its local out-of-transit level."""
    dt, e = phase_offset(t, P, t0); a = np.abs(dt); i = a < 0.5*dur; o = (a > 0.75*dur) & (a < 0.75*dur + max(wing*dur, 0.12))
    e0 = e.min(); m = e.max() - e0 + 1; k = e - e0; cnt = lambda x: np.bincount(k[x], minlength=m).astype(float)
    ni, no = cnt(i), cnt(o); fi, fo = np.bincount(k[i], f[i], m), np.bincount(k[o], f[o], m); sg = np.bincount(k[i], sig[i], m)
    need = cov*dur/binsize; g = (ni >= max(need, 1)) & (no >= 0.5*max(need, 1))
    with np.errstate(all="ignore"): dep = fo/no - fi/ni; err = beta*sg/ni*np.sqrt(1/ni + 1/no)
    return dict(epoch=np.arange(m)[g] + e0, depth=dep[g], err=err[g], tc=t0 + (np.arange(m)[g] + e0)*P, n_in=ni[g])


def red_noise(t, f, sig, dur, binsize):
    """beta = robust scatter of `dur`-long box means over the white-noise expectation."""
    L = max(int(round(dur/binsize)), 1); n = np.round((t - t[0])/binsize).astype(int); good = np.nonzero(n[L-1:] - n[:len(n)-L+1] == L - 1)[0] if L > 1 else np.arange(len(n))
    if len(good) < 100: return 1.0
    c = np.cumsum(np.r_[0, (f - 1)/sig]); z = (c[good+L] - c[good])/np.sqrt(L); return float(max(1.0, mad_std(z)))


def vet(lc, rho, sg, keep=None, flux=None):
    """All light-curve level diagnostics for a refined signal `sg` (period, t0, dur, depth)."""
    t, f, sig = lc["t"], (lc["f"] if flux is None else flux), lc["sig"]
    if keep is not None: t, f, sig = t[keep], f[keep], sig[keep]
    P, t0, dur, b = sg["period"], sg["t0"], sg["dur"], lc["binsize"]; w = 1/sig**2; beta = red_noise(t, f, sig, dur, b)
    out = dict(sg); out["beta"] = beta; u = uniqueness(t, f, w, P, t0, dur); out.update({"ms_"+k: v for k, v in u.items()})
    out["snr_pink"] = u["pri"]/max(u["fred"], beta)
    ev = events(t, f, sig, P, t0, dur, b, beta); n = len(ev["depth"]); out["n_tr"] = n
    if n >= 2:
        W = 1/ev["err"]**2; d = np.sum(W*ev["depth"])/W.sum(); s = ev["depth"]/ev["err"]; out.update(ev_depth=d, ev_err=W.sum()**-0.5, ev_snr=d*W.sum()**0.5)
        chi = np.sum(W*(ev["depth"] - d)**2); out.update(chi2=chi, chi2_p=float(stats.chi2.sf(chi, n-1)))
        jk = [(np.sum(W*ev["depth"]) - W[i]*ev["depth"][i])/np.sqrt(W.sum() - W[i]) for i in np.argsort(-s)[:3]]; out["snr_wo_best"] = float(min(jk)); out["best_ev_snr"] = float(s.max())
        od = ev["epoch"] % 2 == 1; r = []
        for m in (od, ~od): r.append((np.sum((W*ev["depth"])[m])/W[m].sum(), W[m].sum()**-0.5) if m.sum() else (np.nan, np.nan))
        out.update(odd=r[0][0], odd_err=r[0][1], even=r[1][0], even_err=r[1][1], odd_even_sigma=float(abs(r[0][0] - r[1][0])/np.hypot(r[0][1], r[1][1])))
        # persistence: depth in up to four equal-information time slices
        cw = np.cumsum(W)/W.sum(); sl = np.minimum((cw*4 - 1e-9).astype(int), 3); q = [(np.sum((W*ev["depth"])[sl == k])/W[sl == k].sum(), W[sl == k].sum()**-0.5) for k in range(4) if np.any(sl == k)]
        out["slices"] = [[float(x), float(y)] for x, y in q]
        # transits close to data gaps (>0.3 d) are prone to systematics
        g = np.nonzero(np.diff(t) > 0.3)[0]; ed = np.sort(np.r_[t[0], t[g], t[g+1], t[-1]]); k = np.clip(np.searchsorted(ed, ev["tc"]), 1, len(ed)-1)
        out["f_edge"] = float(np.mean(np.minimum(np.abs(ev["tc"] - ed[k-1]), np.abs(ed[k] - ev["tc"])) < 0.5))
    # secondary eclipse at phase 0.5
    h = events(t, f, sig, P, t0 + 0.5*P, dur, b, beta)
    if len(h["depth"]): W = 1/h["err"]**2; out.update(sec05=float(np.sum(W*h["depth"])/W.sum()), sec05_err=float(W.sum()**-0.5), sec05_sigma=float(np.sum(W*h["depth"])/W.sum()**0.5))
    out["dur_ratio"] = float(dur/tdur_max(P, rho))
    return out


class Skyline:
    """Hour-by-hour behaviour of all survey stars (24_skyline.py). `check` returns, for each transit, the fraction of stars within `rad` degrees that dip at the same time."""
    def __init__(self, path):
        z = np.load(path); self.H0 = float(z["H0"]); o = np.argsort(z["hour"], kind="stable"); self.hour, self.tic, self.z = z["hour"][o], z["tic"][o], z["z"][o]; self.pos = {int(t): (r, d) for t, r, d in zip(z["stars"], z["ra"], z["dec"])}
        s = z["stars"]; self.ix = {int(t): k for k, t in enumerate(s)}; self.xyz = np.c_[np.cos(np.radians(z["dec"]))*np.cos(np.radians(z["ra"])), np.cos(np.radians(z["dec"]))*np.sin(np.radians(z["ra"])), np.sin(np.radians(z["dec"]))]; self.row = np.array([self.ix[int(t)] for t in np.unique(self.tic)]); self.k = np.searchsorted(np.unique(self.tic), self.tic); self.star = self.row[self.k]
    def check(self, ra, dec, tc, dur, skip, rad=11.0, zcut=-2.5):
        v = np.array([np.cos(np.radians(dec))*np.cos(np.radians(ra)), np.cos(np.radians(dec))*np.sin(np.radians(ra)), np.sin(np.radians(dec))]); near = (self.xyz @ v) > np.cos(np.radians(rad))
        if skip in self.ix: near[self.ix[skip]] = False
        out = []
        for t in tc:
            a, b = np.searchsorted(self.hour, [np.floor((t - dur/2 - self.H0)*24), np.floor((t + dur/2 - self.H0)*24) + 1]); s, z = self.star[a:b], self.z[a:b]; g = near[s]
            if g.sum() < 5: out.append((np.nan, 0)); continue
            u, inv = np.unique(s[g], return_inverse=True); m = np.bincount(inv, z[g])/np.sqrt(np.bincount(inv)); out.append((float(np.mean(m < zcut)), len(u)))
        return np.array(out)


CUTS = ("n_tr", "snr_wo_best", "dur_ratio", "ms_ter", "ms_pos", "ms_fred", "odd_even_sigma", "f_edge")


def cut_tests(x):
    """Quality cuts of the survey, one by one, for a table with one detection per row (columns snr_pink and CUTS). True means passed; the keys name the failure."""
    return {"fewer than three transits": x.n_tr >= 3,
            "one transit carries the signal": (x.snr_wo_best > 5) & (x.snr_wo_best > 0.82*np.sqrt((x.n_tr - 1).clip(lower=0)/x.n_tr.clip(lower=1))*x.snr_pink),
            "duration implausible": x.dur_ratio.between(0.25, 1.25),
            "comparable dip or brightening elsewhere": (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink),
            "odd and even depths differ": ~(x.odd_even_sigma > 3.5),
            "half of the transits next to gaps": x.f_edge < 0.5}


def cuts(x):
    """All quality cuts together."""
    return np.logical_and.reduce(list(cut_tests(x).values()))
