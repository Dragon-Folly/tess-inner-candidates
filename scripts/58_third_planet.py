"""Could a third planet cause the irregular timing of planet c? Orbits of three planets integrated with REBOUND (pip install rebound) for the periods that the two isolated dips allow.
usage: 58_third_planet.py [systems per case]      output: results/third_planet.csv"""
import sys, numpy as np, pandas as pd, rebound
N = int((sys.argv[1:] + ["40"])[0]); MS, ME = 0.905, 3.0035e-6; OBS = np.array([0, 25, 97, 98, 99, 100]); rng = np.random.default_rng(4); R = []      # the six transits of c seen by TESS, counted in orbits
def swing(Pd, md, emax, mb=5.4, mc=8.4):
    s = rebound.Simulation(); s.units = ("day", "AU", "Msun"); s.add(m=MS)
    for P, m in ((9.995, mb), (28.8961, mc), (Pd, md)): s.add(m=m*ME, P=P, e=rng.uniform(0, emax), omega=rng.uniform(0, 2*np.pi), l=rng.uniform(0, 2*np.pi), inc=np.pi/2)
    s.integrator = "whfast"; s.dt = 0.4; s.move_to_com(); p = s.particles; T = []
    for _ in range(int(2905/s.dt)):          # a transit: c crosses in front of the star
        x0, near = p[2].x - p[0].x, p[2].z > p[0].z; s.steps(1); x1 = p[2].x - p[0].x
        if x0*x1 < 0 and near: T.append(s.t - x1/(p[2].vx - p[0].vx))
    if len(T) < 101: return np.nan, np.nan
    t, e = np.array(T[:101]), np.arange(101); o = t[OBS]; return 24*np.ptp(t - np.polyval(np.polyfit(e, t, 1), e)), 24*np.ptp(o - np.polyval(np.polyfit(OBS, o, 1), OBS))
for Pd, md in ((None, 0), (57.309, 6.5), (58.901, 6.5), (62.365, 6.5), (75.729, 6.5)):
    for emax in (0.05,) if Pd is None else (0.02, 0.05, 0.10):
        a = np.array([swing(Pd or 5000.0, md or 1e-6, emax) for _ in range(N)]); R.append(dict(third_planet_d=Pd or 0, max_eccentricity=emax, median_swing_h=round(float(np.nanmedian(a[:, 0])), 2), p16_h=round(float(np.nanpercentile(a[:, 0], 16)), 2), p84_h=round(float(np.nanpercentile(a[:, 0], 84)), 2), share_as_large_as_observed=round(float(np.nanmean(a[:, 1] >= 3.4)), 3))); print(R[-1], flush=True)
pd.DataFrame(R).to_csv("results/third_planet.csv", index=False)
