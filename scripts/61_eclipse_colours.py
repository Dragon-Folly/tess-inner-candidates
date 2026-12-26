"""How much shallower can an eclipse be in Gaia's G band than in the TESS band? Every pair of stars from the MIST isochrones (one eclipsed, one adding constant light), for a neighbour with the observed colour.
usage: 61_eclipse_colours.py      input: data/mist/ (60_fetch_inputs.py)      output: results/eclipse_colours.json"""
import json, numpy as np
R = []
for f in ("p0.00", "m0.50"):
    fn = f"data/mist/MIST_v1.2_feh_{f}_afe_p0.0_vvcrit0.4_UBVRIplus.iso.cmd"
    for l in open(fn):
        if l.startswith("# EEP"): n = l[1:].split()
        if l.startswith("#") or not l.strip(): continue
        v = l.split(); R.append([float(v[n.index(c)]) for c in ("log10_isochrone_age_yr", "phase", "Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3", "TESS")])
R = np.array(R); R = R[np.isin(np.round(R[:, 0], 2), (8.0, 9.0, 9.7, 10.1)) & (R[:, 1] <= 3) & (R[:, 1] >= 0)]; G, B, P, T = R[:, 2:].T; ok = np.isfinite(R).all(1) & (G < 16) & (G > -4); G, B, P, T = G[ok], B[ok], P[ok], T[ok]; rng = np.random.default_rng(1); F = lambda m: 10**(-0.4*m)
i = rng.integers(0, len(G), 6_000_000); j = rng.integers(0, len(G), 6_000_000); dm = rng.uniform(-8, 8, 6_000_000)          # star j (eclipsed) at any distance, that is any offset in magnitude
g, b, p, t = (F(m[i]) for m in (G, B, P, T)); gj, bj, pj, tj = (F(m[j] + dm) for m in (G, B, P, T)); col = -2.5*np.log10((b + bj)/(p + pj)); fT, fG = tj/(t + tj), gj/(g + gj); out = {}
for name, need, lo, hi in (("planet b", 0.073, 0.0, 9.9), ("planet c", 0.123, 0.0, 9.9), ("planet b, neighbour with BP-RP 0.6-0.9", 0.073, 0.6, 0.9), ("planet c, neighbour with BP-RP 0.6-0.9", 0.123, 0.6, 0.9)):
    k = (fT >= need) & (col > lo) & (col < hi); r = (fG/fT)[k]; out[name] = dict(min_ratio=round(float(r.min()), 2), min_depth_in_G_pct=round(100*need*float(r.min()), 1), n=int(k.sum())); print(name, out[name])
json.dump(out, open("results/eclipse_colours.json", "w"), indent=1)
