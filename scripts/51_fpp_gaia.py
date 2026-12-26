"""TRICERATOPS false-positive probabilities with the Gaia DR4 constraints of 49 (neighbours) and 50 (companions). Run with .venv-tri.
Two changes against 32b: (1) companions are drawn from the simulated population that Gaia and SOAR still allow, and their scenarios are scaled by the share that survives; (2) the probability of each nearby star is multiplied by the Bayes factor of its own Gaia light curve.
usage: 51_fpp_gaia.py {4298|1892} {b|c} nruns seed [soar]      soar = control: SOAR image only, must reproduce 32b"""
import sys, json, re, os, tempfile, numpy as np, pandas as pd
CONTROL = "soar" in sys.argv; sys.argv = [a for a in sys.argv if a != "soar"]; src = open("scripts/32b_fpp_run.py").read().split("cc = f\"data/external")[0]; exec(compile(src, "32b", "exec"))
c = json.load(open(f"results/companions_{key}.json")); share = c["companion_rate"]*c["surviving"]["SOAR and catalogue only" if CONTROL else "all"]; f = pd.read_csv(f"data/target/companions_{key}{'_soar' if CONTROL else ''}.csv"); f["semi-major axis(AU)"], f["eccentricity"] = 1000.0, 0.0; tmp = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False); f.to_csv(tmp, index=False); tmp.close()   # constant orbit columns: the tool would otherwise drop close companions a second time
# with pandas 3 the tool fails on this file, because it writes into a read-only column: give it plain writable arrays instead
import triceratops.marginal_likelihoods as ml
from types import SimpleNamespace
class _Table(dict):
    def __getitem__(self, k): return SimpleNamespace(values=dict.__getitem__(self, k)) if isinstance(k, str) else _Table({a: np.array(b[k]) for a, b in self.items()})
ml.read_csv = lambda fn: _Table({k: np.array(v) for k, v in pd.read_csv(fn).items()})
# the star of TOI-4298 has been measured again (55_star.py); the TIC values assume solar metallicity
if key == "4298" and not CONTROL:
    a = json.load(open("results/star_4298.json")); i = T.stars.index[0]
    for c1, v in (("mass", a["adopted"]["mass"][0]), ("rad", a["adopted"]["radius"][0]), ("Teff", a["adopted"]["teff"][0]), ("plx", a["inputs"]["parallax"][0])): T.stars.loc[i, c1] = v
# Bayes factor of each neighbour from its Gaia light curve, matched to the TIC by position
g = pd.read_csv(f"results/gaia_neighbours_{key if sig == 'b' else key + sig}.csv", dtype={"source_id": str}); G = pd.read_csv(f"data/gaia/tic{d['tic']}.csv", dtype={"source_id": str}).set_index("source_id"); B = {}
for r in T.stars.itertuples():
    if r.Index == 0: continue
    s = np.hypot((G.ra - r.ra)*np.cos(np.radians(r.dec)), G.dec - r.dec)*3600; j = s.idxmin(); m = g[g.source_id == j]
    if s[j] < 3 and len(m): B[str(r.ID)] = (j, float(np.exp(max(float(m.lnB.iloc[0]), -200))))
if not CONTROL: print("neighbours tested with Gaia:", {k: f"{v[1]:.1e}" for k, v in B.items()})
R, COMP = [], ("STP", "PTP", "PEB", "PEBx2P", "SEB", "SEBx2P")
for k in range(nrun):
    t = time.time(); np.random.seed(seed + k); T.calc_probs(time=np.array(q["time"]), flux_0=np.array(q["flux"]), flux_err_0=q["err"], P_orb=q["P"], molusc_file=tmp.name, filt="TESS", contrast_curve_file=f"data/external/exofop_{d['tic']}/soar_contrast.csv", N=1000000, parallel=True, verbose=0, exptime=10/1440, nsamples=5)
    p = T.probs[["ID", "scenario", "prob"]].copy(); p["ID"] = p.ID.astype(str); p.loc[p.scenario.isin(COMP), "prob"] *= share
    if not CONTROL:
        for i, (_, b) in B.items(): p.loc[(p.ID == i) & p.scenario.str.startswith("N"), "prob"] *= b
    p["prob"] /= p.prob.sum(); near = p.scenario.str.startswith("N"); planet = p[p.scenario.isin(["TP", "PTP", "DTP"])].prob.sum(); R.append(dict(FPP=float(1 - planet), NFPP=float(p[near].prob.sum()), probs={a: float(b) for a, b in p.groupby("scenario").prob.sum().items()}, near={a: float(b) for a, b in p[near].groupby("ID").prob.sum().items()})); print(f"run {k}: FPP {R[-1]['FPP']:.3e} NFPP {R[-1]['NFPP']:.3e} STP {R[-1]['probs']['STP']:.3e} ({time.time()-t:.0f} s)", flush=True)
os.unlink(tmp.name); F, N = np.array([r["FPP"] for r in R]), np.array([r["NFPP"] for r in R]); print(f"TOI-{key} {sig}{' CONTROL (SOAR only, no Gaia)' if CONTROL else ' with Gaia DR4'}: FPP {F.mean():.3e} +- {F.std():.1e}; NFPP {N.mean():.3e} +- {N.std():.1e}")
json.dump(dict(runs=R, FPP=[F.mean(), F.std()], NFPP=[N.mean(), N.std()], companion_share=share), open(f"results/fpp_gaia_{key}{sig}{'_control' if CONTROL else ''}_{seed}.json", "w"), indent=1)
