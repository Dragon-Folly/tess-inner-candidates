"""Gaia DR4 epoch data of a bright, single-looking star: per-pass along-scan positions and radial velocities, ready for tests of unseen companions."""
import re, numpy as np, pandas as pd

def _arr(s): return np.array([float(x) if x.strip() not in ("", "null", "NaN", "nan", "None") else np.nan for x in re.sub(r"[()\[\]]", "", str(s)).split(",")])
def _bool(s): return np.array([x.strip().lower() == "true" for x in re.sub(r"[()\[\]]", "", str(s)).split(",")])

def astrometry(fn):
    """One row per field-of-view pass: time (yr from J2017.5), scan angle (rad), along-scan position (mas) and error, parallax factor."""
    r = []
    for q in pd.read_csv(fn).itertuples():
        al, er, ps, tm, us = _arr(q.centroid_pos_al), _arr(q.centroid_pos_error_al), _arr(q.scan_pos_angle), _arr(q.obs_time_tcb), _bool(q.used_by_agis_al); n = min(map(len, (al, er, ps, tm, us))); al, er, ps, tm, us = (v[:n] for v in (al, er, ps, tm, us)); k = np.isfinite(al) & np.isfinite(er) & us
        if k.sum() < 4: continue
        m = np.median(al[k]); s = 1.4826*np.median(np.abs(al[k] - m)); k &= np.abs(al - m) < 4*max(s, np.median(er[k])); w = 1/er[k]**2
        r.append(((np.mean(tm[k]) + q.obs_time_bary_corr)/1e9/86400/365.25 - 7.5, np.radians(np.mean(ps[k])), np.sum(w*al[k])/w.sum(), w.sum()**-0.5, q.parallax_factor_al, k.sum()))
    return pd.DataFrame(r, columns="yr psi al err pf n".split()).sort_values("yr").reset_index(drop=True)

def design(d, order=1):
    """Position, parallax, proper motion (order 1), acceleration (2), jerk (3)."""
    s, c = np.sin(d.psi), np.cos(d.psi); X = [s, c, d.pf]
    for k in range(1, order + 1): X += [d.yr**k*s, d.yr**k*c]
    return np.column_stack(X)

def velocity(fn):
    d = pd.read_csv(fn); d = d[(d.rv_invalid_reason == 0) & d.radial_velocity.notna()]; t = d.obs_time_rv.to_numpy(); return pd.DataFrame(dict(yr=(t + 2455197.5 - 2451545.0)/365.25 + 2000 - 2017.5, rv=d.radial_velocity.to_numpy(), err=d.radial_velocity_error.to_numpy())).sort_values("yr").reset_index(drop=True)
