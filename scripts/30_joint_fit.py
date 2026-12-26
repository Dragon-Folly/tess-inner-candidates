"""Joint transit fit of the two signals of one star (batman + emcee).
Local quadratic baselines (one per transit window) are marginalised analytically, so that detrending uncertainty enters the depths.
usage: 30_joint_fit.py {1892|4298} [free|prior] [nstep]      free = no stellar-density prior"""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, json, time, numpy as np, pathlib, emcee, batman
from transitsearch import clean, vet, fit
CFG = {
 "1892": dict(tic=63698669, b=(9.550597, 1363.10218, 0.139), c=(29.3505, 3202.52, 0.207), ttv=False, mask=[(3000, 1364.63, 0.24), (3000, 4269.36, 0.2)], R=(0.7953, 0.0424), M=(0.950, 0.121), rho=(2.663, 0.589), T=(5431, 125), u=(0.33, 0.23)),
 "4298": dict(tic=146282666, b=(9.9950089, 1389.334, 0.204), c=(28.8963, 1398.40, 0.33), ttv=[1398.40, 2120.66, 4201.32, 4230.14, 4259.08, 4287.90], mask=[(3000, 2116.48, 0.2), (3000, 4236.90, 0.2)], R=(1.266, 0.056), M=(0.905, 0.057), rho=(0.628, 0.092), T=(6000, 136), u=(0.25, 0.28))}      # star of TOI-4298: 55_star.py
key, mode, NSTEP = sys.argv[1], (sys.argv[2:] + ["prior"])[0], int((sys.argv[3:] + ["6000"])[0]); C = CFG[key]; tic = C["tic"]; BIN = 10/1440.; HALF = 0.42; SS = 5
z = np.load(f"data/lc_short/tic{tic}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=z["quality"]); Pb, Tb, Db = C["b"]; Pc, Tc, Dc = C["c"]; tc = np.array(C["ttv"]) if C["ttv"] else None
def offc(t): return vet.phase_offset(t, Pc, Tc)[0] if tc is None else (t[:, None] - tc)[np.arange(len(t)), np.abs(t[:, None] - tc).argmin(1)]
known = lambda t: (np.abs(vet.phase_offset(t, Pb, Tb)[0]) < 0.75*Db) | (np.abs(offc(t)) < 0.75*Dc)
lc = clean.prepare(d, binsize=BIN, window=1.0, mask=known, trim=True); t, y, s, sec = lc["t"], lc["raw"], lc["sig"], lc["sector"]
bad = np.zeros(len(t), bool)
for p, t0, u in C["mask"]: bad |= np.abs(vet.phase_offset(t, p, t0)[0]) < 0.6*u
# windows: one per transit; overlapping windows are merged
w = np.where((np.abs(vet.phase_offset(t, Pb, Tb)[0]) < HALF) | (np.abs(offc(t)) < HALF), 1, 0)*~bad; i = np.nonzero(w)[0]; cut = np.nonzero((np.diff(t[i]) > 0.25) | (np.diff(sec[i]) != 0))[0] + 1; seg = np.split(i, cut); keep = []
for g in seg:
    inb, inc = np.abs(vet.phase_offset(t[g], Pb, Tb)[0]) < Db/2, np.abs(offc(t[g])) < Dc/2; o = ~(inb | inc)
    if (inb.sum() >= 5 or inc.sum() >= 5) and o.sum() >= 12: keep.append(g)
i = np.concatenate(keep); t, y, s = t[i], y[i], s[i]; n = np.cumsum([0] + [len(g) for g in keep]); W = [slice(a, b) for a, b in zip(n[:-1], n[1:])]; Q = []
for k in W: x = (t[k] - t[k].mean())/HALF; X = np.vander(x, 3)/s[k][:, None]; Q.append(np.linalg.qr(X)[0])
nb = len({int(e) for e in vet.phase_offset(t, Pb, Tb)[1][np.abs(vet.phase_offset(t, Pb, Tb)[0]) < Db/2]}); print(f"TOI-{key} (TIC {tic}): {len(t)} ten-minute bins in {len(W)} windows, {nb} transits of the inner signal", flush=True)
Eb = np.round((np.median(t) - Tb)/Pb); tb0 = Tb + Eb*Pb; Ec = np.round((np.median(t) - Tc)/Pc); tc0 = Tc + Ec*Pc if tc is None else None
names = ["T_b", "P_b", "k_b", "b_b", "k_c", "b_c", "lnrho", "u1", "u2", "lnj"] + (["T_c", "P_c"] if tc is None else [f"Tc{k}" for k in range(len(tc))]); nd = len(names); near = np.abs(vet.phase_offset(t, Pb, Tb)[0]) < 0.25; nearc = np.abs(offc(t)) < 0.35
par = batman.TransitParams(); par.ecc, par.w, par.limb_dark = 0., 90., "quadratic"
def tm(tt, P, t0, k, b, rho, u): 
    a = fit.a_over_r(P, rho); par.per, par.t0, par.rp, par.a, par.inc, par.u = P, t0, k, a, np.degrees(np.arccos(min(b/a, 1))), list(u); return batman.TransitModel(par, tt, supersample_factor=SS, exp_time=BIN, max_err=0.5).light_curve(par) - 1
def model(x):
    rho = np.exp(x[6]); m = np.zeros(len(t)); m[near] += tm(t[near], x[1], x[0], x[2], x[3], rho, x[7:9])
    if tc is None: m[nearc] += tm(t[nearc], x[11], x[10], x[4], x[5], rho, x[7:9])
    else:
        dt = (t[nearc][:, None] - x[10:]); dt = dt[np.arange(len(dt)), np.abs(dt).argmin(1)]; m[nearc] += tm(dt, Pc, 0.0, x[4], x[5], rho, x[7:9])
    return m
def lnp(x):
    if not (0 < x[2] < 0.2 and 0 < x[4] < 0.2 and 0 <= x[3] < 1 + x[2] and 0 <= x[5] < 1 + x[4] and np.log(0.02) < x[6] < np.log(300) and 0 < x[7] < 1 and 0 < x[8] < 1 and x[7] + x[8] < 1 and -1 < x[9] < 1): return -np.inf
    if abs(x[0] - tb0) > 0.1 or abs(x[1] - Pb) > 0.002: return -np.inf
    if tc is None and (abs(x[10] - tc0) > 0.1 or abs(x[11] - Pc) > 0.01): return -np.inf
    if tc is not None and np.any(np.abs(x[10:] - tc) > 0.15): return -np.inf
    p = -0.5*(((x[7] - C["u"][0])/0.1)**2 + ((x[8] - C["u"][1])/0.1)**2)
    if mode == "prior": p += -0.5*((np.exp(x[6]) - C["rho"][0])/C["rho"][1])**2 + x[6]
    r = (y - model(x))/s; c2 = r @ r
    for k, q in zip(W, Q): v = q.T @ r[k]; c2 -= v @ v
    return p - 0.5*c2*np.exp(-2*x[9]) - (len(t) - 3*len(W))*x[9]
rng = np.random.default_rng(7); x0 = np.r_[tb0, Pb, 0.0155, 0.35, 0.031, 0.35, np.log(C["rho"][0]), C["u"][0], C["u"][1], 0.0, [tc0, Pc] if tc is None else tc]; sc = np.r_[3e-3, 3e-5, 7e-4, 0.15, 7e-4, 0.15, 0.1, 0.05, 0.05, 0.02, [2e-3, 1e-4] if tc is None else np.full(len(tc), 4e-3)]
if key == "4298": x0[2], x0[4] = 0.0152, 0.021
NW = 48; p0 = []
while len(p0) < NW:
    q = x0 + sc*rng.normal(size=nd); q[3], q[5] = abs(q[3]), abs(q[5])
    if np.isfinite(lnp(q)): p0.append(q)
tt = time.time(); [lnp(x0) for _ in range(50)]; print(f"{(time.time()-tt)*20:.2f} ms per likelihood", flush=True)
S = emcee.EnsembleSampler(NW, nd, lnp, moves=[(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.1), (emcee.moves.StretchMove(), 0.2)]); st = S.run_mcmc(np.array(p0), NSTEP//3); S.reset(); S.run_mcmc(st, NSTEP); F = S.get_chain(flat=True, thin=10); L = S.get_log_prob(flat=True, thin=10); tau = S.get_autocorr_time(tol=0); print(f"{NSTEP} steps in {time.time()-tt:.0f} s; acceptance {S.acceptance_fraction.mean():.2f}; autocorrelation {tau.max():.0f} steps ({NSTEP*NW/tau.max():.0f} independent samples)", flush=True)
rng = np.random.default_rng(1); m = len(F); R = rng.normal(*C["R"], m); Mst = np.exp(F[:, 6])*R**3/1.4098 if mode == "free" else rng.normal(*C["M"], m); T = rng.normal(*C["T"], m); out = dict(tic=tic, mode=mode, n_windows=len(W), n_bins=len(t), Tref_b=tb0, acceptance=float(S.acceptance_fraction.mean()), tau=float(tau.max()), par={})
def put(k, v): q = np.percentile(v, [50, 15.865, 84.135, 0.135, 99.865]); out["par"][k] = [float(q[0]), float(q[2] - q[0]), float(q[0] - q[1]), float(q[3]), float(q[4])]; print(f"  {k:14s} {q[0]:.7g} +{q[2]-q[0]:.2g} -{q[0]-q[1]:.2g}   (3-sigma range {q[3]:.6g} .. {q[4]:.6g})")
for j, nme in enumerate(names): put(nme, F[:, j])
rho = np.exp(F[:, 6]); put("rho_star_cgs", rho)
for p, P, k, b in (("b", F[:, 1], F[:, 2], F[:, 3]), ("c", F[:, 11] if tc is None else np.full(m, Pc), F[:, 4], F[:, 5])):
    a = fit.a_over_r(P, rho); D = np.array([fit.t14(P[q], k[q], b[q], rho[q]) for q in range(0, m, max(m//4000, 1))]); put(f"T14_{p}_h", D*24); put(f"aR_{p}", a); put(f"Rp_{p}", k*R*109.076); au = (np.abs(Mst)*(P/365.25)**2)**(1/3); put(f"a_{p}_au", au); put(f"S_{p}", (R/au)**2*(T/5772)**4); put(f"Teq_{p}", T*np.sqrt(R*0.00465047/au/2)); put(f"depth_{p}_ppm", 1e6*k**2*(1 - 0*k)); put(f"inc_{p}", np.degrees(np.arccos(np.clip(b/a, 0, 1))))
put("T0_b_first", F[:, 0] - Eb*F[:, 1]); 
if tc is None: put("T0_c_S69", F[:, 10] - Ec*F[:, 11])
best = F[np.argmax(L)]; mb = model(best); r = (y - mb)/s; c2 = r @ r - sum(np.sum((q.T @ r[k])**2) for k, q in zip(W, Q)); r0 = y/s
def c2_without(which):
    x = best.copy(); x[2 if which == "b" else 4] = 1e-6; q0 = (y - model(x))/s; return q0 @ q0 - sum(np.sum((q.T @ q0[k])**2) for k, q in zip(W, Q))
out["chi2"] = [float(c2), int(len(t) - 3*len(W) - nd)]; out["dchi2_b"] = float(c2_without("b") - c2); out["dchi2_c"] = float(c2_without("c") - c2); print(f"chi2 {c2:.1f} for {out['chi2'][1]} degrees of freedom; removing the inner signal raises chi2 by {out['dchi2_b']:.1f}, removing the outer one by {out['dchi2_c']:.1f}"); out["best"] = dict(zip(names, map(float, best)))
base = np.zeros(len(t))
for k, q in zip(W, Q): v = (y[k] - mb[k])/s[k]; base[k] = (q @ (q.T @ v))*s[k]
np.savez_compressed(f"results/fit_{key}_{mode}.npz", t=t, y=y, s=s, base=base, model=mb, samples=F[:: max(m//6000, 1)], names=names, meta=json.dumps(out)); json.dump(out, open(f"results/fit_{key}_{mode}.json", "w"), indent=1)
