"""Planet c of TOI-4298: depth of every single transit, odd against even, and a search for a second eclipse half an orbit later.
usage: 62_outer_planet.py      input: results/fit_4298_prior.npz (30_joint_fit.py), data/lc_short/      output: results/transit_depths_4298c.json"""
import json, numpy as np
from transitsearch import clean, vet
z = np.load("results/fit_4298_prior.npz", allow_pickle=True); M = json.loads(str(z["meta"])); b, p = M["best"], M["par"]; t, y, s = z["t"], z["y"] - z["base"], z["s"]*np.exp(b["lnj"]); D, Db = p["T14_c_h"][0]/24, p["T14_b_h"][0]/24; Tc = np.array([b[f"Tc{k}"] for k in range(6)]); inner = np.abs(vet.phase_offset(t, b["P_b"], b["T_b"])[0]) < 0.6*Db; r = []
for c, S in zip(Tc, (3, 30, 104, 105, 106, 107)):          # mean flux inside against outside, local baseline from the joint fit removed
    d = t - c; i = (np.abs(d) < 0.42*D) & ~inner; o = (np.abs(d) > 0.58*D) & (np.abs(d) < 0.42) & ~inner; w, v = 1/s[i]**2, 1/s[o]**2; r.append((1e6*(np.sum(v*y[o])/v.sum() - np.sum(w*y[i])/w.sum()), 1e6*np.sqrt(1/w.sum() + 1/v.sum()), int(i.sum()))); print(f"transit in Sector {S}: {r[-1][0]:.0f} +- {r[-1][1]:.0f} ppm ({r[-1][2]} points of 10 minutes)")
a = np.array(r); W = 1/a[:, 1]**2; mean = lambda k: ((W[k]*a[k, 0]).sum()/W[k].sum(), W[k].sum()**-0.5); mu = mean(np.arange(6)); chi2 = float((W*(a[:, 0] - mu[0])**2).sum()); odd, even = mean(np.array([0, 2, 4])), mean(np.array([1, 3, 5])); print(f"mean {mu[0]:.0f} +- {mu[1]:.0f} ppm, chi2 for equal depths {chi2:.1f} for 5; odd {odd[0]:.0f} +- {odd[1]:.0f}, even {even[0]:.0f} +- {even[1]:.0f}")
# half an orbit after (or before) each transit: a box as long as the transit with a local baseline; the timing may be off by some hours, so nearby positions are tried as well
f = np.load("data/lc_short/tic146282666.npz"); L = clean.prepare({k: f[k] for k in ("time", "flux", "sector", "quality")}, binsize=10/1440, window=1.0, mask=None, trim=False); T, Y, E = L["t"], L["raw"], L["sig"]; use = np.abs(vet.phase_offset(T, b["P_b"], b["T_b"])[0]) > 0.6*Db; use &= np.min(np.abs(T[:, None] - np.r_[Tc, 2116.48, 4236.90]), 1) > 0.18; P = 28.896
def box(c, deg, half=0.75):
    k = (np.abs(T - c) < half) & use; i = np.abs(T[k] - c) < D/2
    if i.sum() < 20 or (T[k] < c - D/2).sum() < 12 or (T[k] > c + D/2).sum() < 12: return None
    x = T[k] - c; A = np.c_[x[:, None]**np.arange(deg + 1), i]/E[k][:, None]; q = np.linalg.lstsq(A, Y[k]/E[k], rcond=None)[0]; return -1e6*q[-1], 1e6*np.linalg.inv(A.T @ A)[-1, -1]**0.5
C = sorted({round(c + h, 3) for c in Tc for h in (-P/2, P/2)}); C = [c for j, c in enumerate(C) if j == 0 or c - C[j-1] > 1]; S = {}
for deg in (1, 2):
    v = [(c, *x) for c in C for x in [box(c, deg)] if x]; q = np.array(v); w = 1/q[:, 2]**2; S[deg] = (float((w*q[:, 1]).sum()/w.sum()), float(w.sum()**-0.5), len(v)); red = max(1, ((q[:, 1] - S[deg][0])**2*w).sum()/max(len(v) - 1, 1))**0.5; print(f"half an orbit away, baseline of degree {deg}: {S[deg][0]:.0f} +- {S[deg][1]*red:.0f} ppm from {len(v)} events: " + ", ".join(f"{c:.1f}: {x:.0f}+-{e:.0f}" for c, x, e in v)); S[deg] = (S[deg][0], S[deg][1]*red, len(v))
json.dump(dict(depths=a.tolist(), mean=list(mu), chi2=chi2, odd=list(odd), even=list(even), half_orbit={str(k): list(v) for k, v in S.items()}), open("results/transit_depths_4298c.json", "w"), indent=1)
