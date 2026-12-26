"""Collect every tabulated number of the paper from the result files into paper/values.json (strings in Typst markup), so that no table entry is typed by hand."""
import json, numpy as np, pandas as pd
from transitsearch.vet import cuts
F = {k: json.load(open(f"results/fit_{k}.json")) for k in ("1892_prior", "1892_free", "4298_prior", "4298_free")}; V = {}
def pm(q, n, scale=1.0, off=0.0):          # median with 1-sigma errors, n decimals; symmetric when the two errors round to the same value
    m, a, b = q[0]*scale + off, q[1]*scale, q[2]*scale; f = lambda x: f"{x:.{n}f}"
    return f"${f(m)} plus.minus {f(max(a, b))}$" if f(a) == f(b) else f"${f(m)}^(+{f(a)})_(-{f(b)})$"
for k in ("1892", "4298"):
    p = F[k + "_prior"]["par"]; g = F[k + "_free"]["par"]; t = {}
    t["P_b"] = pm(p["P_b"], 6); t["T_b"] = pm(p["T0_b_first"], 3); t["P_c"] = pm(p["P_c"], 5) if "P_c" in p else "28.896 (fixed)"; t["T_c"] = pm(p["T0_c_S69"], 3) if "T0_c_S69" in p else "free times"
    for a, n, s in (("k", 5, 1), ("depth_{}_ppm", 0, 1), ("T14_{}_h", 2, 1), ("b", 2, 1), ("aR", 1, 1), ("inc", 1, 1), ("Rp", 2, 1), ("a_{}_au", 4, 1), ("S", 0, 1), ("Teq", 0, 1)):
        for c in "bc": key = a.format(c) if "{" in a else f"{a}_{c}"; t[key] = pm(p[key], n if not (a == "S" and c == "c" and k == "1892") else 1, s)
    t["rho_prior"], t["rho_free"] = pm(p["rho_star_cgs"], 2), pm(g["rho_star_cgs"], 2); t["Rp_b_free"] = pm(g["Rp_b"], 2); t["dchi2_b"], t["dchi2_c"], t["chi2"] = (f"{F[k + '_prior'][x]:.1f}" if not isinstance(F[k + "_prior"][x], list) else str(F[k + "_prior"][x]) for x in ("dchi2_b", "dchi2_c", "chi2")); V["fit" + k] = t
S = json.load(open("results/survey_summary.json")); V["survey"] = S
N0 = {k: pd.read_parquet(f"results/null_sample_{k}.parquet") for k in ("FGK", "M", "TOI")}; K = {k: int(d.k.max() + 1) for k, d in N0.items()}; NC = {k: d[cuts(d)] for k, d in N0.items()}      # scrambled light curves; K = scrambles per star
def expected(x, y):     # number of false alarms expected in one pass over the real survey, with its Poisson error (the M-dwarf search stopped at SDE 8)
    c = {k: int(((d.snr_pink > x) & (d.sde > (max(y, 8) if k == "M" else y))).sum()) for k, d in NC.items()}; return c, sum(c[k]/K[k] for k in c), sum(c[k]/K[k]**2 for k in c)**0.5
f1 = lambda v: f"{v:.0f}" if v >= 9.5 else f"{v:.1f}"
R = {}
for n in S["thresholds"]: c, e, de = expected(*map(float, n.split("/"))); R[n] = dict(counts=c, expected=f1(e), error=f1(de))
c, e, de = expected(8.05, 11.2); V["null"] = dict(total=f"{sum((d.search_pass == 1).sum() for d in N0.values()):,}", n={k: f"{(d.search_pass == 1).sum():,}" for k, d in N0.items()}, per_star={k: str(v) for k, v in K.items()}, rows=R, candidate=dict(counts=c, expected=e)); print("at the level of the TOI-1892 signal:", c, e)
V["thresholds"] = [[k.replace("/", " / "), str(v["real"].get("FGK", 0)), str(v["real"].get("M dwarf", 0)), str(v["real"].get("TOI host", 0)), str(v["distinct_signals"]), f"{R[k]['expected']} ± {R[k]['error']}"] for k, v in S["thresholds"].items()]
D = json.load(open("results/survey_summary.json"))["thresholds"]["7/7.5"]["labels"]; V["labels"] = D
U = pd.read_csv("results/unlisted_diagnostics.csv"); V["unlisted"] = [[str(r.tic), f"{r.period_d:.4f}", f"{r.depth_ppm:,}", f"{r.snr:.1f}", f"{r.sde:.1f}", str(r.n_transits), r.reason[0].upper() + r.reason[1:]] for r in U.sort_values("snr", ascending=False).itertuples()]
V["fpp"] = {}
for n, f in (("1892b", "1892b_100"), ("1892b_nocc", "1892b_400_nocc"), ("1892c", "1892c_200"), ("4298b", "4298b_300")): j = json.load(open(f"results/fpp_{f}.json")); V["fpp"][n] = [f"{j['FPP'][0]:.4f} ± {j['FPP'][1]:.4f}", f"{j['NFPP'][0]:.4f} ± {j['NFPP'][1]:.4f}"]
# TOI-4298: star, Gaia test of the neighbours, companion limits, final false-positive probabilities, single transits
J = json.load(open("results/star_4298.json")); A, FO = J["adopted"], J["formal"]; V["star"] = {k: f"${A[k][0]:.{n}f} plus.minus {A[k][1]:.{n}f}$" for k, n in (("mass", 3), ("radius", 3), ("teff", 0), ("lum", 2), ("rho_cgs", 2), ("logg", 2), ("feh", 2), ("distance", 1))}; V["star"]["age"] = pm(FO["age"], 0)
def rows(n):
    g = pd.read_csv(f"results/gaia_neighbours_{n}.csv", dtype={"source_id": str}); return [[f"{r.sep:.1f}", f"{r.G:.1f}", f"{r.eclipse_needed_pct:.0f}" if r.eclipse_needed_pct >= 10 else f"{r.eclipse_needed_pct:.1f}", str(r.n_in_dip), f"{r.measured_eclipse_pct:.2f} ± {r.err_pct:.2f}".replace("-", "−"), f"{r.upper_3sigma_pct:.1f}"] for r in g.itertuples()]
V["gaia"] = {"4298b": rows("4298"), "4298c": rows("4298c"), "1892b": rows("1892")}
def sci(x): e = int(np.floor(np.log10(x))); return f"${x/10**e:.0f} times 10^({e})$"
V["fpp_gaia"] = {}
for n, fn in (("4298b", "fpp_gaia_4298b_500"), ("4298c", "fpp_gaia_4298c_500"), ("4298b_control", "fpp_gaia_4298b_control_600"), ("4298c_control", "fpp_gaia_4298c_control_600"), ("1892b", "fpp_gaia_1892b_500")): j = json.load(open(f"results/{fn}.json")); V["fpp_gaia"][n] = dict(FPP=sci(j["FPP"][0]), NFPP=sci(j["NFPP"][0]), FPP_pct=f"{100*j['FPP'][0]:.2g}", NFPP_pct=f"{100*j['NFPP'][0]:.2g}", worst=f"{100*max(r['FPP'] for r in j['runs']):.2g}")
C = json.load(open("results/companions_4298.json")); V["companions"] = {k: f"{100*v:.1f}" for k, v in C["surviving"].items()}; V["companions"]["stars"] = f"{100*C['companion_rate']*C['surviving']['all']:.1f}"
D = json.load(open("results/transit_depths_4298c.json")); V["depths_c"] = dict(mean=f"${D['mean'][0]:.0f} plus.minus {D['mean'][1]:.0f}$", chi2=f"{D['chi2']:.1f}", odd=f"${D['odd'][0]:.0f} plus.minus {D['odd'][1]:.0f}$", even=f"${D['even'][0]:.0f} plus.minus {D['even'][1]:.0f}$", half=f"${D['half_orbit']['1'][0]:.0f} plus.minus {D['half_orbit']['1'][1]:.0f}$"); T = json.load(open("results/timing_summary_4298.json")); V["timing"] = dict(P=f"{T['P_all']:.3f}", chi2=f"{T['chi2_all']:.0f}", S30_h=f"{abs(T['without_S30']['left_out_minus_pred_min'])/60:.1f}", S30_chi2=f"{T['without_S30']['chi2']:.1f}", S3_h=f"{abs(T['without_S3']['left_out_minus_pred_min'])/60:.1f}", S3_chi2=f"{T['without_S3']['chi2']:.1f}", signs=[T['without_S30']['left_out_minus_pred_min'] < 0, T['without_S3']['left_out_minus_pred_min'] > 0])
X = pd.read_csv("results/gaia_control.csv"); V["control"] = [[str(r.tic), f"{r.period:.3f}", f"{r.tess_depth_pct:.1f}", str(r.gaia_n), f"{r.gaia_drop_pct:.1f}", f"{r.gaia_scatter_pct:.1f}"] for r in X.itertuples()]
N = pd.read_csv("results/next_transits.csv"); V["next"] = {k: [[u, f"{b:.3f}"] for u, b in zip(g.utc, g.bjd_tdb)] for k, g in N.groupby("signal")}
json.dump(V, open("paper/values.json", "w"), indent=1, ensure_ascii=False); print(json.dumps({k: V[k] for k in ("thresholds", "labels", "fpp", "null")}, ensure_ascii=False))
