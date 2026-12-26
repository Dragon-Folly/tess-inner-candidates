"""Which unseen companion stars are still possible? Simulated binaries against Gaia DR4 positions and velocities and the SOAR speckle image (run with .venv-tri).
Companions follow the statistics that TRICERATOPS itself uses (periods above 2,500 d); each one is weighted by how well it fits the data.
usage: 50_gaia_companions.py {4298|1892} [n]      output: results/companions_<key>.json and data/target/companions_<key>.csv (input for 51_fpp_gaia.py)"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "src")
from transitsearch import gaia
from triceratops.priors import lnprior_bound_TP, sample_q_companion
from triceratops.funcs import flux_relation
key = sys.argv[1]; N = int((sys.argv[2:] + ["300000"])[0]); C = {"4298": dict(tic=146282666, sid=4967249906845494144, M=0.905, plx=8.018, G=9.53, soar=2021.75), "1892": dict(tic=63698669, sid=2315199685663097984, M=0.95, plx=10.237, G=10.44, soar=2020.83)}[key]
rng = np.random.default_rng(7); M1, plx = C["M"], C["plx"]
# population: cumulative number of companions out to a given separation, exactly as in the TRICERATOPS prior, inverted for random draws
sep = np.geomspace(1, 2e4, 6000); F = np.exp(lnprior_bound_TP(M1, plx, sep*plx/1000)); F = np.maximum.accumulate(np.nan_to_num(F)); Ftot = F[-1]; a = np.interp(rng.uniform(0, Ftot, N), F, sep); q = sample_q_companion(rng.random(N), M1); P = np.sqrt(a**3/(M1*(1 + q)))
e, ci, Om, om, M0 = rng.uniform(0, 0.95, N), rng.uniform(-1, 1, N), *(rng.uniform(0, 2*np.pi, (3, N))); si = np.sqrt(1 - ci**2)
fT = flux_relation(q*M1)/flux_relation(np.array([M1])); dI = -2.5*np.log10(np.clip(fT, 1e-9, None)); beta = q/(1 + q) - fT/(1 + fT)      # motion of the common image (and of blended lines) relative to the barycentre
def orbit(t, k):          # position of the companion relative to the primary (AU, east and north) and its radial velocity (km/s)
    m = (M0[k, None] + 2*np.pi*t[None]/P[k, None]) % (2*np.pi); ek = e[k, None]; E = m + ek*np.sin(m)/(1 - np.sin(m + ek) + np.sin(m))
    for _ in range(12): E = E - (E - ek*np.sin(E) - m)/(1 - ek*np.cos(E))
    X, Y = np.cos(E) - ek, np.sqrt(1 - ek**2)*np.sin(E); co, so, cO, sO = np.cos(om[k]), np.sin(om[k]), np.cos(Om[k]), np.sin(Om[k]); ak = a[k, None]
    north = ak*((co*cO - so*sO*ci[k])[:, None]*X + (-so*cO - co*sO*ci[k])[:, None]*Y); east = ak*((co*sO + so*cO*ci[k])[:, None]*X + (-so*sO + co*cO*ci[k])[:, None]*Y)
    nu = np.arctan2(np.sqrt(1 - ek**2)*np.sin(E), np.cos(E) - ek); rv = (2*np.pi*a[k]*si[k]/P[k]/np.sqrt(1 - e[k]**2)*4.74047)[:, None]*(np.cos(nu + om[k, None]) + (e[k]*co)[:, None]); return east, north, rv
# data: along-scan positions, with extra noise until the single-star solution has a reduced chi2 of 1; that solution (position, parallax, proper motion) is fitted again for every companion
d = gaia.astrometry(f"data/gaia_dr4/epoch_astrometry_{C['sid']}.csv"); jit = 0.0
while True:
    w = 1/np.sqrt(d.err**2 + jit**2).to_numpy(); A = gaia.design(d)*w[:, None]; Q, _ = np.linalg.qr(A); y = d.al.to_numpy()*w; y = y - Q @ (Q.T @ y)
    if (y**2).sum()/(len(d) - 5) <= 1: break
    jit += 0.002
v = gaia.velocity(f"data/gaia_dr4/epoch_rv_{C['sid']}.csv"); wv = 1/v.err.to_numpy(); qv = wv/np.sqrt((wv**2).sum()); yv = v.rv.to_numpy()*wv; yv = yv - qv*(qv @ yv); ta, tv, S, Cc = d.yr.to_numpy(), v.yr.to_numpy(), np.sin(d.psi.to_numpy()), np.cos(d.psi.to_numpy()); cc = np.loadtxt(f"data/external/exofop_{C['tic']}/soar_contrast.csv", delimiter=",")
la, lv, rho = np.empty(N), np.empty(N), np.empty(N)
for i in range(0, N, 5000):
    k = np.arange(i, min(i + 5000, N)); E_, N_, _ = orbit(ta, k); s = -plx*beta[k, None]*(E_*S + N_*Cc)*w; la[k] = s @ y - 0.5*((s**2).sum(1) - ((s @ Q)**2).sum(1)); _, _, r = orbit(tv, k); r = -beta[k, None]*r*wv; lv[k] = r @ yv - 0.5*((r**2).sum(1) - (r @ qv)**2); E_, N_, _ = orbit(np.array([C["soar"] - 2017.5]), k); rho[k] = plx/1000*np.hypot(E_, N_)[:, 0]
image = np.where(rho < cc[0, 0], 0.0, np.interp(rho, cc[:, 0], cc[:, 1])); seen = np.where(rho <= 3.15, dI < image, C["G"] + dI < 20.0)      # beyond 3.15 arcsec: Gaia lists no star with the same parallax
W = {"SOAR and catalogue only": (~seen).astype(float), "velocities only": np.exp(np.minimum(lv, 5)), "positions only": np.exp(np.minimum(la, 5)), "all": (~seen)*np.exp(np.minimum(la + lv, 5))}; out = dict(key=key, n=N, companion_rate=float(Ftot), extra_noise_mas=jit, passes=len(d), rv_passes=len(v), surviving={k: float(x.mean()) for k, x in W.items()})
print(f"TOI-{key}: companion rate (P > 2500 d) {Ftot:.3f}; extra noise {jit:.3f} mas"); [print(f"   still possible after {k}: {100*x.mean():.2f}% of companions = {100*Ftot*x.mean():.2f}% of stars") for k, x in W.items()]
print("   by mass ratio, SOAR only -> all:", ", ".join(f"q {lo:.1f}-{hi:.1f}: {100*W['SOAR and catalogue only'][z].mean():.1f}% -> {100*W['all'][z].mean():.2f}%" for lo, hi in ((0.1, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 1.01)) for z in [(q >= lo) & (q < hi)]))
wa = W["all"]; o = np.argsort(a); cs = np.cumsum(wa[o])/wa.sum(); print("   surviving companions: separation 5/50/95%:", [round(float(a[o][np.searchsorted(cs, x)]), 1) for x in (0.05, 0.5, 0.95)], "AU; effective sample", int(wa.sum()**2/(wa**2).sum()))
i = rng.choice(N, 1000000, p=wa/wa.sum()); pd.DataFrame({"mass ratio": q[i], "semi-major axis(AU)": a[i], "eccentricity": e[i]}).to_csv(f"data/target/companions_{key}.csv", index=False, float_format="%.5f"); i = rng.choice(N, 1000000, p=W["SOAR and catalogue only"]/W["SOAR and catalogue only"].sum()); pd.DataFrame({"mass ratio": q[i], "semi-major axis(AU)": a[i], "eccentricity": e[i]}).to_csv(f"data/target/companions_{key}_soar.csv", index=False, float_format="%.5f")
json.dump(out, open(f"results/companions_{key}.json", "w"), indent=1); j = rng.choice(N, 40000, replace=False); np.savez_compressed(f"results/companions_{key}.npz", a=a[j].astype("f4"), q=q[j].astype("f4"), rho=rho[j].astype("f4"), seen=seen[j], la=la[j].astype("f4"), lv=lv[j].astype("f4"))
