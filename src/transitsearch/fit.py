"""Transit model (batman) + affine-invariant MCMC (emcee) with a stellar-density prior."""
import numpy as np, batman
RHO_SUN = 1.4098; G_CGS = 6.674e-8


def a_over_r(P, rho_cgs): return (G_CGS*rho_cgs*(P*86400)**2/(3*np.pi))**(1/3)


def model(t, P, t0, k, b, rho, u, ss=None, exp=2/1440.):
    p = batman.TransitParams(); p.per = P; p.t0 = t0; p.rp = k; p.a = a_over_r(P, rho); c = b/p.a
    if c >= 1: return np.ones_like(t)
    p.inc = np.degrees(np.arccos(c)); p.ecc = 0.; p.w = 90.; p.u = list(u); p.limb_dark = "quadratic"
    m = batman.TransitModel(p, t, supersample_factor=ss or 1, exp_time=exp) if ss else batman.TransitModel(p, t); return m.light_curve(p)


def t14(P, k, b, rho):
    a = a_over_r(P, rho); inc = np.arccos(np.clip(b/a, 0, 1)); x = np.sqrt(np.clip((1 + k)**2 - b**2, 0, None))/(a*np.sin(inc)); return P/np.pi*np.arcsin(np.clip(x, 0, 1))


def run_mcmc(t, f, s, P0, T0, k0, rho, erho, u=(0.25, 0.25), eu=0.1, tref=None, nwalk=48, nburn=1500, nstep=3000, exp=2/1440., ss=3, seed=1, rho_prior=True, dP=None, dT=0.05):
    """Parameters: T0, P, k = Rp/R*, b, ln rho [g/cc], u1, u2, baseline, ln(noise factor). t0 is moved to the centre of the data to decorrelate T0 and P."""
    import emcee
    base = t.max() - t.min(); dP = dP or 0.05*P0/(base/P0); lo = np.array([T0 - dT, P0 - dP, 0.0, 0.0, np.log(0.05), 0, 0, 0.99, -1.5]); hi = np.array([T0 + dT, P0 + dP, 0.3, 1.3, np.log(500), 1, 1, 1.01, 1.5])
    def lp(x):
        if np.any(x < lo) or np.any(x > hi) or x[3] >= 1 + x[2] or x[5] + x[6] > 1: return -np.inf
        r = np.exp(x[4]); q = -0.5*(((x[5] - u[0])/eu)**2 + ((x[6] - u[1])/eu)**2)
        if rho_prior: q += -0.5*((r - rho)/erho)**2 + x[4]
        m = model(t, x[1], x[0], x[2], x[3], r, (x[5], x[6]), ss, exp)*x[7]; j = np.exp(x[8]); return q - 0.5*np.sum(((f - m)/(s*j))**2) - len(t)*x[8]
    rng = np.random.default_rng(seed); p0 = np.array([T0, P0, k0, 0.3, np.log(rho), u[0], u[1], 1.0, 0.0]); sc = np.array([2e-3, dP/50, 0.05*k0, 0.1, 0.05, 0.03, 0.03, 1e-5, 0.01]); x0 = p0 + sc*rng.normal(size=(nwalk, 9)); x0[:, 3] = np.abs(x0[:, 3])
    S = emcee.EnsembleSampler(nwalk, 9, lp); st = S.run_mcmc(x0, nburn); S.reset(); S.run_mcmc(st, nstep); return S
