"""Collect every tabulated number of the paper from the result files into paper/values.json (strings in Typst markup), so that no table entry is typed by hand."""
import json, numpy as np, pandas as pd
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
def cuts(x): return (x.n_tr >= 3) & (x.snr_wo_best > 0.82*np.sqrt((x.n_tr - 1).clip(lower=0)/x.n_tr.clip(lower=1))*x.snr_pink) & (x.snr_wo_best > 5) & x.dur_ratio.between(0.25, 1.25) & (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink) & ~(x.odd_even_sigma > 3.5) & (x.f_edge < 0.5)
N0 = {k: pd.read_parquet(f"results/null_sample_{k}.parquet") for k in ("FGK", "M", "TOI")}; K = {k: int(d.k.max() + 1) for k, d in N0.items()}; NC = {k: d[cuts(d)] for k, d in N0.items()}      # scrambled light curves; K = scrambles per star
def expected(x, y):     # number of false alarms expected in one pass over the real survey, with its Poisson error (the M-dwarf search stopped at SDE 8)
    c = {k: int(((d.snr_pink > x) & (d.sde > (max(y, 8) if k == "M" else y))).sum()) for k, d in NC.items()}; return c, sum(c[k]/K[k] for k in c), sum(c[k]/K[k]**2 for k in c)**0.5
f1 = lambda v: f"{v:.0f}" if v >= 9.5 else f"{v:.1f}"
R = {}
for n in S["thresholds"]: c, e, de = expected(*map(float, n.split("/"))); R[n] = dict(counts=c, expected=f1(e), error=f1(de))
c, e, de = expected(8.05, 11.2); V["null"] = dict(total=f"{sum(len(d) for d in N0.values()):,}", n={k: f"{len(d):,}" for k, d in N0.items()}, per_star={k: str(v) for k, v in K.items()}, rows=R, candidate=dict(counts=c, expected=e)); print("at the level of the TOI-1892 signal:", c, e)
V["thresholds"] = [[k.replace("/", " / "), str(v["real"].get("FGK", 0)), str(v["real"].get("M dwarf", 0)), str(v["real"].get("TOI host", 0)), str(v["distinct_signals"]), f"{R[k]['expected']} ± {R[k]['error']}"] for k, v in S["thresholds"].items()]
D = json.load(open("results/survey_summary.json"))["thresholds"]["7/7.5"]["labels"]; V["labels"] = D
U = pd.read_csv("results/unlisted_diagnostics.csv"); V["unlisted"] = [[str(r.tic), f"{r.period_d:.4f}", f"{r.depth_ppm:,}", f"{r.snr:.1f}", f"{r.sde:.1f}", str(r.n_transits), r.reason[0].upper() + r.reason[1:]] for r in U.sort_values("snr", ascending=False).itertuples()]
V["fpp"] = {}
for n, f in (("1892b", "1892b_100"), ("1892b_nocc", "1892b_400_nocc"), ("1892c", "1892c_200"), ("4298b", "4298b_300")): j = json.load(open(f"results/fpp_{f}.json")); V["fpp"][n] = [f"{j['FPP'][0]:.4f} ± {j['FPP'][1]:.4f}", f"{j['NFPP'][0]:.4f} ± {j['NFPP'][1]:.4f}"]
N = pd.read_csv("results/next_transits.csv"); V["next"] = {k: [[u, f"{b:.3f}"] for u, b in zip(g.utc, g.bjd_tdb)] for k, g in N.groupby("signal")}
json.dump(V, open("paper/values.json", "w"), indent=1, ensure_ascii=False); print(json.dumps({k: V[k] for k in ("thresholds", "labels", "fpp", "null")}, ensure_ascii=False))
