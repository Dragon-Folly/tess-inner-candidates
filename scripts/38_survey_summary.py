"""Survey bookkeeping from the per-star search files: distinct stars, signals that pass the quality cuts, and how often scrambled light curves do the same.
Writes results/survey_real.csv, results/survey_null.csv and results/survey_summary.json. The same cuts are applied to real and scrambled data."""
import json, glob, pathlib, numpy as np, pandas as pd
DIRS = (("fgk", "FGK"), ("mdwarf2", "M dwarf"), ("toihost", "TOI host")); PKL = {"fgk": "fgk", "mdwarf2": "md", "toihost": "toihost"}
def cuts(x): return (x.n_tr >= 3) & (x.snr_wo_best > 0.82*np.sqrt((x.n_tr - 1).clip(lower=0)/x.n_tr.clip(lower=1))*x.snr_pink) & (x.snr_wo_best > 5) & x.dur_ratio.between(0.25, 1.25) & (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink) & ~(x.odd_even_sigma > 3.5) & (x.f_edge < 0.5)
stars, scr, sectors, real, null = {}, {}, {}, [], []
for d, lab in DIRS:
    lst = pd.read_pickle(f"results/{PKL[d]}_detections.pkl").drop_duplicates(["tic", "k"]).set_index(["tic", "k"]).lab.fillna("")
    J = [json.load(open(f)) for f in sorted(glob.glob(f"results/{d}/tic*.json"))]; stars[lab] = {j["tic"] for j in J}; scr[lab] = sum("null" in j for j in J); sectors[lab] = sum(j["nsec"] for j in J)
    for j in J:
        real += [dict(survey=lab, tic=j["tic"], k=k, names=lst.get((j["tic"], k), None), **{a: b for a, b in x.items() if not isinstance(b, (list, dict))}) for k, x in enumerate(j["found"])]
        null += [dict(survey=lab, tic=j["tic"], **{a: b for a, b in x.items() if not isinstance(b, (list, dict))}) for x in j.get("null", [])]
R, N = pd.DataFrame(real), pd.DataFrame(null); print("detections before cuts", len(R), "without label row", R.names.isna().sum()); R, N = R[cuts(R)].copy(), N[cuts(N)].copy(); L = R.names.fillna("").str
R["label"] = np.select([L.contains("PLANET"), L.contains("TOI"), L.contains("SPOC"), L.len() > 0], ["planet", "TOI/CTOI", "TCE", "other list"], "unlisted")
for x in (R, N): x["dur_h"], x["depth_ppm"], x["snr"], x["sde"], x["period"], x["t0"] = (x.dur*24).round(2), (x.depth*1e6).round(0).astype(int), x.snr_pink.round(2), x.sde.round(2), x.period.round(5), x.t0.round(3)
R = R.sort_values("snr", ascending=False); N = N.sort_values("snr", ascending=False); R[["survey", "tic", "period", "t0", "dur_h", "depth_ppm", "snr", "sde", "n_tr", "label"]].to_csv("results/survey_real.csv", index=False); N[["survey", "tic", "period", "dur_h", "depth_ppm", "snr", "sde", "n_tr"]].to_csv("results/survey_null.csv", index=False)
keep = []
for tic, g in R.groupby("tic", sort=False):          # the same signal found in two samples counts once
    P = []
    for i, p in zip(g.index, g.period):
        if all(abs(p/q - 1) > 0.01 for q in P): P.append(p); keep.append(i)
D = R.loc[keep].copy()          # a signal counts as listed if any of its rows has a match (the samples were labelled with successive versions of the list)
for i in D.index[D.label == "unlisted"]:
    o = R[(R.tic == D.tic[i]) & (np.abs(R.period/D.period[i] - 1) < 0.01) & (R.label != "unlisted")]
    if len(o): D.loc[i, "label"] = o.label.iloc[0]
D[["survey", "tic", "period", "t0", "dur_h", "depth_ppm", "snr", "sde", "n_tr", "label"]].to_csv("results/survey_distinct.csv", index=False)
every = set().union(*stars.values()); out = dict(searches={k: len(v) for k, v in stars.items()}, total_searches=sum(map(len, stars.values())), distinct_stars=len(every), star_sectors=sectors, scrambled=scr, thresholds={})
print({k: len(v) for k, v in stars.items()}, "searches; distinct stars", len(every), "; star-sectors", sectors, "; scrambled light curves", scr)
for a, b in ((7, 7.5), (7.5, 8), (7.5, 9), (8, 8.5), (10, 12)):
    f = lambda x: x[(x.snr_pink > a) & (x.sde > b)]; r = dict(real=f(R).groupby("survey").size().to_dict(), distinct_signals=len(f(D)), distinct_stars=int(f(D).tic.nunique()), labels=f(D).label.value_counts().to_dict(), scrambled=f(N).drop_duplicates(["survey", "tic"]).groupby("survey").size().to_dict()); out["thresholds"][f"{a}/{b}"] = r; print(f"S/N>{a}, SDE>{b}:", r)
json.dump(out, open("results/survey_summary.json", "w"), indent=1)
