"""Mass, radius, temperature and age of TOI-4298 from the MIST isochrones (Choi et al. 2016; Dotter 2016), Gaia and 2MASS photometry, the Gaia DR4 parallax and a spectroscopic metallicity.
input: data/mist/MIST_v1.2_feh_*_vvcrit0.4_UBVRIplus.iso.cmd (https://mist.science)      output: results/star_4298.json"""
import json, sys, numpy as np, pandas as pd
FEH = {-0.75: "m0.75", -0.50: "m0.50", -0.25: "m0.25", 0.0: "p0.00"}; BANDS = ["Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3", "2MASS_J", "2MASS_H", "2MASS_Ks"]; EXT = np.array([0.86, 1.06, 0.65, 0.29, 0.18, 0.12])      # extinction in each band per magnitude of A_V, for a G star
OBS = np.array([9.5222, 9.8026, 9.0690, 8.584, 8.271, 8.221]); ERR = np.hypot([0.003, 0.003, 0.004, 0.019, 0.029, 0.021], 0.02)      # Gaia DR3 (the system of the models) and 2MASS; 0.02 mag added for the models
PLX = (7.9556 + 0.0623, 0.015)      # Gaia DR4 parallax minus the bias listed with it in DR4
MET = (-0.48, 0.10)                 # Gaia DR4 spectrum -0.50 (-0.58 after calibration of [M/H]), CHIRON -0.56, Gaia DR4 colours -0.37
def load(fn):
    names, rows = None, []
    for ln in open(fn):
        if ln.startswith("# EEP"): names = ln[1:].split()
        elif ln.strip() and not ln.startswith("#"): rows.append(ln.split())
    d = pd.DataFrame(np.array(rows, float), columns=names); return d[(d.EEP >= 202) & (d.EEP <= 605)]
KEY = ["initial_mass", "star_mass", "log_Teff", "log_g", "log_L", "[Fe/H]"] + BANDS; T = {}; AGES = None
for f, s in FEH.items(): d = load(f"data/mist/MIST_v1.2_feh_{s}_afe_p0.0_vvcrit0.4_UBVRIplus.iso.cmd"); d["la"] = d["log10_isochrone_age_yr"].round(3); T[f] = d[(d.la > 9.0) & (d.la < 10.15)]
AG = sorted(set.intersection(*[set(d.la) for d in T.values()])); E = np.arange(202, 606); C = np.full((len(FEH), len(AG), len(E), len(KEY)), np.nan)
for i, d in enumerate(T.values()):
    for j, a in enumerate(AG): g = d[d.la == a]; C[i, j, g.EEP.astype(int) - 202] = g[KEY].to_numpy()
# finer grid: linear interpolation at fixed evolutionary phase in metallicity, age and phase
def refine(X, old, new, axis): X = np.moveaxis(X, axis, 0); k = np.clip(np.searchsorted(old, new, "right") - 1, 0, len(old) - 2); w = (new - np.asarray(old)[k])/(np.asarray(old)[k + 1] - np.asarray(old)[k]); w = w.reshape((-1,) + (1,)*(X.ndim - 1)); return np.moveaxis(X[k]*(1 - w) + X[k + 1]*w, 0, axis)
E2 = np.arange(202, 520, 0.5); F2 = np.arange(-0.75, 0.0001, 0.025); A2 = np.arange(9.05, 10.1301, 0.01); C = refine(C, list(FEH), F2, 0); C = refine(C, AG, A2, 1); C = refine(C, E, E2, 2)
dm = np.abs(np.gradient(C[..., 0], axis=2)); lnp = np.log(np.maximum(dm, 1e-12)) - 2.35*np.log(C[..., 0]) + (A2*np.log(10))[None, :, None]      # Salpeter mass function, constant star-formation rate
par = {k: C[..., KEY.index(k)] for k in KEY}; M = C[..., len(KEY) - len(BANDS):]; lnp = lnp - 0.5*((par["[Fe/H]"] - MET[0])/MET[1])**2; tot, best = None, []
for av in np.arange(0, 0.2001, 0.01):          # extinction: 0.05 +- 0.04 mag, not negative
    mu = 5*np.log10(100/PLX[0]); r = OBS - mu - av*EXT - M; em = 5/np.log(10)*PLX[1]/PLX[0]; q = lnp - 0.5*((r/ERR)**2).sum(-1) - 0.5*((av - 0.05)/0.04)**2; best.append(np.where(np.isfinite(q), q, -np.inf))
L = np.logaddexp.reduce(best); k = np.unravel_index(np.argmax(L), L.shape); W = np.exp(L - L.max()); W[~np.isfinite(W)] = 0; W = (W/W.sum()).ravel(); rng = np.random.default_rng(3); s = rng.choice(W.size, 60000, p=W)
Ms, Te, lg, lL, fe = (par[x].ravel()[s] for x in ("star_mass", "log_Teff", "log_g", "log_L", "[Fe/H]")); Te = 10**Te; em = PLX[1]/PLX[0]; R = np.sqrt(10**lL)*(5772/Te)**2*(1 + em*rng.normal(size=len(s))); age = 10**(np.broadcast_to(A2[None, :, None], L.shape).ravel()[s] - 9)
def sm(x, d=3): a = np.percentile(x, [15.87, 50, 84.13]); return [round(float(a[1]), d), round(float(a[2] - a[1]), d), round(float(a[1] - a[0]), d)]
rho = Ms/R**3; out = dict(mass=sm(Ms), radius=sm(R), teff=sm(Te, 0), logg=sm(np.log10(27400*Ms/R**2)), lum=sm(10**lL), age=sm(age, 1), rho_sun=sm(rho), rho_cgs=sm(1.408*rho), feh=sm(fe)); print("formal results:", out); print("residuals at the best point (mag):", dict(zip(BANDS, np.round((OBS - 5*np.log10(100/PLX[0]) - M[k]), 3))), "ERR", ERR.round(3))
# systematic floors between model grids for Sun-like stars (Tayar et al. 2022): 4% in radius, 5% in mass, 2% in temperature... added in quadrature
fin = dict(mass=[out["mass"][0], float(np.hypot(np.mean(out["mass"][1:]), 0.05*out["mass"][0]))], radius=[out["radius"][0], float(np.hypot(np.mean(out["radius"][1:]), 0.042*out["radius"][0]))], teff=[out["teff"][0], float(np.hypot(np.mean(out["teff"][1:]), 0.02*out["teff"][0]))], feh=list(MET), age=out["age"], lum=[out["lum"][0], float(np.hypot(np.mean(out["lum"][1:]), 0.02*out["lum"][0]))])
fin["rho_cgs"] = [1.408*fin["mass"][0]/fin["radius"][0]**3, 1.408*fin["mass"][0]/fin["radius"][0]**3*np.sqrt((fin["mass"][1]/fin["mass"][0])**2 + (3*fin["radius"][1]/fin["radius"][0])**2)]; fin["logg"] = [float(np.log10(27400*fin["mass"][0]/fin["radius"][0]**2)), 0.04]; fin["distance"] = [1000/PLX[0], 1000/PLX[0]*PLX[1]/PLX[0]]
json.dump(dict(formal=out, adopted=fin, inputs=dict(photometry=dict(zip(BANDS, OBS)), parallax=PLX, feh=MET)), open("results/star_4298.json", "w"), indent=1, default=float); print("adopted:", {a: [round(float(v), 4) for v in b] for a, b in fin.items()})
