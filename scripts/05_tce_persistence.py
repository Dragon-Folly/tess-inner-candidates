"""Unlisted TCEs with physically plausible durations that recur, with growing significance, in independent SPOC multi-sector runs."""
import sys, pathlib, numpy as np, pandas as pd, concurrent.futures as cf
CAT = pathlib.Path(sys.argv[1])
use = ["ticid", "tce_plnt_num", "tce_period", "tce_time0bt", "tce_duration", "tce_depth", "tce_prad", "tce_num_transits", "tce_robstat", "tce_max_mult_ev", "tce_max_sngle_ev", "tce_bin_oedp_stat", "tce_ws_maxmes", "boot_fap",
       "tce_cap_stat", "tce_hap_stat", "tce_ditco_msky", "tce_ditco_msky_err", "tce_sradius", "tce_steff", "tce_slogg", "tce_sdensity", "sectors"]
def rd(f): d = pd.read_csv(f, comment="#", usecols=lambda c: c in use, low_memory=False); d["run"] = f.name.split("-", 1)[1][:11].replace("s00", "").replace("-", "-"); return d
with cf.ThreadPoolExecutor(4) as ex: A = pd.concat(list(ex.map(rd, sorted((CAT/"tce").glob("*.csv")))), ignore_index=True)
for c in use:
    if c not in ("sectors",): A[c] = pd.to_numeric(A[c], errors="coerce")
A.to_parquet(CAT/"tce_all_multi.parquet"); print("TCEs in all multi-sector runs", len(A))
toi = pd.read_csv(CAT/"toi.csv"); ct = pd.read_csv(CAT/"ctoi.csv").rename(columns={"TIC ID": "tid", "Period (days)": "P"}); K = {}
for r in toi.itertuples(): K.setdefault(r.tid, []).append((r.toi, r.pl_orbper, r.tfopwg_disp))
for tid, c, p in zip(ct.tid, ct.CTOI, ct.P): K.setdefault(tid, []).append((c, p, "CTOI"))
def listed(tic, P):
    for n, p, d in K.get(tic, []):
        if p and p > 0 and any(abs(P*a/(p*b) - 1) < 0.004 for a in range(1, 6) for b in range(1, 6)): return True
    return False
last = A[A.run.isin(["01-96", "01-92", "02-72", "14-86", "14-78", "01-69"])].copy()
rho = 10**last.tce_slogg/2.7542e4/last.tce_sradius; last["rho"] = rho
last["tmax"] = 13*(last.tce_period/365.25)**(1/3)*rho**(-1/3); last["dr"] = last.tce_duration/last.tmax
m = (last.tce_max_mult_ev >= 7.1) & (last.tce_num_transits >= 3) & last.tce_period.between(0.5, 80) & (last.tce_prad < 9) & (last.tce_sradius < 1.6) & last.dr.between(0.25, 1.35) & ~((last.tce_steff == 5780) & (last.tce_sradius == 1.0))
c = last[m].copy(); c = c[[not listed(a, b) for a, b in zip(c.ticid, c.tce_period)]]; print("plausible, unlisted:", len(c))
c = c.sort_values("run").drop_duplicates(["ticid", "tce_plnt_num", "run"])
G = {k: v for k, v in A.groupby("ticid")}; rows = []
for r in c.itertuples():
    g = G[r.ticid]; h = g[np.abs(g.tce_period/r.tce_period - 1) < 0.002].copy()
    # same phase?
    ph = (h.tce_time0bt - r.tce_time0bt)/r.tce_period; h = h[np.abs(ph - np.round(ph)) < 0.15]
    rows.append(dict(tic=r.ticid, P=r.tce_period, n=r.tce_num_transits, dep=r.tce_depth, dur=r.tce_duration, dr=r.dr, Rp=r.tce_prad, MES=r.tce_max_mult_ev, SES=r.tce_max_sngle_ev, rob=r.tce_robstat, off=r.tce_ditco_msky, eoff=r.tce_ditco_msky_err,
      oe=r.tce_bin_oedp_stat, ws=r.tce_ws_maxmes, core=r.tce_cap_stat, halo=r.tce_hap_stat, fap=r.boot_fap, Rs=r.tce_sradius, Teff=r.tce_steff, plnt=r.tce_plnt_num, toi=("TOI" if r.ticid in K else ""), run=r.run, hist=" ".join(f"{a}:{b:.1f}" for a, b in zip(h.run, h.tce_max_mult_ev)), nrun=h.run.nunique()))
o = pd.DataFrame(rows).sort_values(["nrun", "rob"], ascending=False).drop_duplicates(["tic", "plnt"]); o.to_csv(CAT/"tce_persistent.csv", index=False)
s = o[(o.nrun >= 2) & (o.SES/o.MES < 0.7) & (o.rob > 6.5) & ((o.off/o.eoff.clip(lower=2.5) < 3) | (o.off < 0)) & (o.ws < 0.8*o.MES)]
pd.set_option("display.width", 260); pd.set_option("display.max_rows", 200); pd.set_option("display.max_colwidth", 90); print("recurring, clean:", len(s))
print(s.sort_values("rob", ascending=False).drop(columns=["fap", "core", "halo"]).to_string(index=False, float_format=lambda x: f"{x:.2f}"))
