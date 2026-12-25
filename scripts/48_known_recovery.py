"""Completeness check: how many known TOIs (planets and candidates, not those marked as false) did the blind survey recover, as a function of the S/N expected from their catalogued depth?
peak_*: a peak above the limits (S/N > 7, SDE > 7.5, or 8 for M dwarfs) at the listed period or at 1/3, 1/2, 2/3, 3/2, 2 or 3 times it; recovered_*: that signal also passes the quality cuts.
Writes results/known_recovery.csv. Expected S/N = depth / scatter * sqrt(points in transit), white noise only, so it is an upper limit for noisy stars."""
import json, os, numpy as np, pandas as pd
from transitsearch import vet
T = pd.read_csv("data/catalogs/exofop_toi.csv").rename(columns={"TIC ID": "tic", "Period (days)": "P", "Duration (hours)": "dur", "Depth (ppm)": "depth", "TFOPWG Disposition": "disp"}); T = T[~T.disp.isin(["FP", "FA"]) & (T.P > 0.5)]
R = []; seen = set()
for d, lab, pmax, bn in (("toihost", "TOI host", 25, 10), ("fgk", "FGK", 25, 10), ("mdwarf2", "M dwarf", 16, 6)):
    for x in T.itertuples():
        f = f"results/{d}/tic{x.tic}.json"
        if not os.path.exists(f) or x.P > pmax or (x.tic, x.TOI) in seen or not (x.depth > 0 and x.dur > 0): continue
        j = json.load(open(f)); n = j["npts"]*bn/1440/x.P; seen.add((x.tic, x.TOI))
        if n < 3: continue
        F = pd.DataFrame(j["found"]).reindex(columns=["period", "snr_pink", *vet.CUTS]).astype(float); P = F.period.to_numpy(); s1 = np.abs(P/x.P - 1) < 0.01; h1 = np.any([np.abs(P/(x.P*h) - 1) < 0.01 for h in (0.5, 2, 1/3, 3, 2/3, 1.5)], axis=0); ok = vet.cuts(F) if len(F) else s1; same, harm, s2, h2 = bool(s1.any()), bool(h1.any()), bool((s1 & ok).any()), bool((h1 & ok).any())
        i = int(np.flatnonzero(s1 if same else h1)[0]) if same or harm else None; fails = "; ".join(k for k, v in vet.cut_tests(F).items() if not v.iloc[i]) if i is not None and not s2 and not h2 else ""; ratio = round(P[i]/x.P, 2) if i is not None else np.nan
        rank = next((i + 1 for i, q in enumerate(j["log"][0]) if abs(q["period"]/x.P - 1) < 0.01), None)
        R.append([lab, x.tic, x.TOI, x.disp, x.P, x.depth, x.dur, round(n, 1), round(x.depth/j["scatter"]*np.sqrt(max(n*x.dur*60/bn, 1)), 1), same, harm and not same, s2, h2 and not s2, ratio, rank, fails])
D = pd.DataFrame(R, columns=["sample", "tic", "toi", "disposition", "period_d", "depth_ppm", "duration_h", "transits_expected", "snr_expected", "peak_found", "peak_at_harmonic", "recovered", "recovered_at_harmonic", "period_ratio_found", "rank_in_first_search", "failed_cuts"]); D.to_csv("results/known_recovery.csv", index=False)
D["bin"] = pd.cut(D.snr_expected, [0, 7, 10, 15, 30, 1e9]); print(D.groupby("bin", observed=False).agg(n=("tic", "size"), peak=("peak_found", "sum"), peak_harmonic=("peak_at_harmonic", "sum"), after_cuts=("recovered", "sum"), after_cuts_harmonic=("recovered_at_harmonic", "sum")).to_string()); m = D[(D.snr_expected > 15) & ~D.peak_found & ~D.peak_at_harmonic].sort_values("snr_expected", ascending=False); print(len(D), "TOIs on", D.tic.nunique(), "stars; no peak above the limits although the expected S/N is > 15:", len(m)); print(m.head(45).to_string(index=False))
# why were the strong ones missed? "ephemeris": the light curve shows less than 40% of the listed depth at the listed times (wrong or drifted period); "below limit": right period, highest peak, but S/N or SDE under the limit; the rest was outranked by other peaks or not reached after three signals
T = T.drop_duplicates("TOI").set_index("TOI"); W = []
for x in m.itertuples():
    ds, lc = {"TOI host": ("toihost", "lc_toi"), "FGK": ("fgk", "lc_fgk"), "M dwarf": ("mdwarf2", "lc_md")}[x.sample]; j = json.load(open(f"results/{ds}/tic{x.tic}.json")); z = np.load(f"data/{lc}/tic{x.tic}.npz"); t, f = z["time"], z["flux"]; ph = (t - (T.loc[x.toi, "Epoch (BJD)"] - 2457000))/x.period_d; n = np.round(ph); ph = np.abs(ph - n)*x.period_d; w = x.duration_h/24; q = []
    for k in np.unique(n):
        i, o = (n == k) & (ph < 0.35*w), (n == k) & (ph > 0.75*w) & (ph < 2*w)
        if i.sum() > 5 and o.sum() > 5: q.append(1e6*(1 - np.nanmedian(f[i])/np.nanmedian(f[o])))
    b = [p for c in j["log"] for p in c if abs(p["period"]/x.period_d - 1) < 0.01]; W.append("ephemeris" if np.median(q) < 0.4*x.depth_ppm else "below limit" if x.rank_in_first_search == 1 else "outranked")
m = m.assign(why=W); print(m[["toi", "disposition", "period_d", "snr_expected", "rank_in_first_search", "why"]].to_string(index=False)); print(m.why.value_counts().to_dict()); D = D.drop(columns="bin").merge(m[["tic", "toi", "why"]], on=["tic", "toi"], how="left").rename(columns={"why": "reason_missed"}); D.to_csv("results/known_recovery.csv", index=False)
s = D[D.snr_expected > 15]; l = s[s.failed_cuts != ""]; print(l.failed_cuts.value_counts().to_string()); print("odd-even failures by period ratio:", l[l.failed_cuts.str.contains("odd")].period_ratio_found.value_counts().to_dict()); json.dump(dict(n=len(s), peak=int(s.peak_found.sum()), peak_harmonic=int(s.peak_at_harmonic.sum()), after_cuts=int(s.recovered.sum()), after_cuts_harmonic=int(s.recovered_at_harmonic.sum()), lost_to_cuts=len(l), lost_by_odd_even=int(l.failed_cuts.str.contains("odd").sum()), no_peak=m.why.value_counts().to_dict()), open("results/known_recovery.json", "w")); print(open("results/known_recovery.json").read())
