"""Find SPOC multi-sector threshold-crossing events (TCEs) that look planetary but are in neither the TOI nor the CTOI list."""
import sys, pathlib, numpy as np, pandas as pd
CAT = pathlib.Path(sys.argv[1])
cols = ["ticid", "tce_plnt_num", "tce_period", "tce_time0bt", "tce_duration", "tce_depth", "tce_depth_err", "tce_prad", "tce_num_transits", "tce_model_snr", "tce_robstat", "tce_max_mult_ev", "tce_max_sngle_ev",
        "tce_bin_oedp_stat", "tce_ws_maxmes", "tce_ws_minmes", "boot_fap", "tce_cap_stat", "tce_hap_stat", "tce_ditco_msky", "tce_ditco_msky_err", "tce_dicco_msky", "tce_dicco_msky_err", "tce_sradius", "tce_steff", "tce_slogg", "tce_ntoi", "tce_impact", "tce_chisqgof", "tce_chisqgofdof", "tce_chisq2", "tce_dof2", "sectors"]
fr = []
for f in ("tess2018206190142-s0001-s0096", "tess2019199201929-s0014-s0086"):
    d = pd.read_csv(CAT/"tce"/f"{f}_dvr-tcestats.csv", comment="#", usecols=lambda c: c in cols, low_memory=False); d["run"] = f[-11:]; fr.append(d); print(f, len(d), "TCEs on", d.ticid.nunique(), "stars")
t = pd.concat(fr, ignore_index=True); t.to_parquet(CAT/"tce_multi.parquet")
toi = pd.read_csv(CAT/"toi.csv")[["tid", "toi", "tfopwg_disp", "pl_orbper"]]; ct = pd.read_csv(CAT/"ctoi.csv").rename(columns={"TIC ID": "tid", "Period (days)": "P"})[["tid", "CTOI", "P", "User Disposition"]]
K = {}
for r in toi.itertuples(): K.setdefault(r.tid, []).append((f"TOI-{r.toi}", r.tfopwg_disp, r.pl_orbper))
for r in ct.itertuples(): K.setdefault(r.tid, []).append((f"CTOI-{r.CTOI}", r[4], r.P))
def rel(tic, P):
    for n, d, p in K.get(tic, []):
        if not (p and p > 0): continue
        for a in range(1, 6):
            for b in range(1, 6):
                if abs(P*a/(p*b) - 1) < 0.004: return n
    return ""
t["match"] = [rel(a, b) for a, b in zip(t.ticid, t.tce_period)]; t["has_toi"] = t.ticid.isin(K)
n = lambda c: pd.to_numeric(t[c], errors="coerce")
sig = n("tce_ditco_msky")/n("tce_ditco_msky_err").clip(lower=2.5)                       # offset significance with a 2.5" systematic floor
steps = [("not in TOI/CTOI lists", t.match == ""), ("MES >= 8", n("tce_max_mult_ev") >= 8), (">= 4 transits", n("tce_num_transits") >= 4), ("P > 1 d", n("tce_period") > 1), ("R_p < 6", n("tce_prad").between(0.3, 6)),
         ("R* < 1.4", n("tce_sradius") < 1.4), ("robust stat >= 7", n("tce_robstat") >= 7), ("no single event dominates", n("tce_max_sngle_ev")/n("tce_max_mult_ev") < 0.6), ("odd-even ok", n("tce_bin_oedp_stat") > 0.02),
         ("bootstrap FAP", n("boot_fap") < 1e-10), ("centroid < 3 sigma", (sig < 3) & (n("tce_ditco_msky") < 15)), ("weak secondary", n("tce_ws_maxmes") < 0.7*n("tce_max_mult_ev")), ("core > halo aperture", (n("tce_cap_stat")/n("tce_hap_stat").replace(0, np.nan)).fillna(9) > 1.2)]
m = pd.Series(True, t.index)
for name, c in steps: m &= c; print(f"{name:28s} {m.sum():6d}")
s = t[m].copy(); s["chi"] = pd.to_numeric(s.tce_chisqgof)/pd.to_numeric(s.tce_chisqgofdof); s.sort_values("tce_max_mult_ev", ascending=False).to_csv(CAT/"tce_unlisted.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(s.sort_values("tce_robstat", ascending=False)[["ticid", "tce_plnt_num", "tce_period", "tce_num_transits", "tce_depth", "tce_duration", "tce_prad", "tce_max_mult_ev", "tce_max_sngle_ev", "tce_robstat", "tce_ditco_msky", "tce_ditco_msky_err", "tce_ws_maxmes", "tce_bin_oedp_stat", "tce_sradius", "tce_steff", "has_toi", "run"]].head(70).to_string(index=False, float_format=lambda x: f"{x:.3f}"))
