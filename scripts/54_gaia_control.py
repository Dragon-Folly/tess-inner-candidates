"""Positive control for 49: does Gaia see the eclipses of known eclipsing binaries at the times that TESS predicts?
Eight eclipsing binaries found by the survey, observed by TESS over several years; same time conversion and same per-pass brightness as in 49. Output: results/gaia_control.csv
input: data/gaia_dr4/control_tic<TIC>.csv (DataLink product EPOCH_PHOTOMETRY_CCD, Gaia DR4)"""
import json, pathlib, re, numpy as np, pandas as pd
EPH = pathlib.Path("data/target/control_binaries.json")          # periods and epochs from the TESS survey; the file is written once from the survey results (results/fgk, results/mdwarf2)
if not EPH.exists():
    T = {49615683: "fgk", 142929481: "fgk", 401889117: "fgk", 165184228: "fgk", 9380768: "fgk", 143350469: "fgk", 281498280: "mdwarf2", 117549840: "mdwarf2"}; O = {}
    for t, r in T.items():
        b = max((f for f in json.load(open(f"results/{r}/tic{t}.json"))["found"] if f["depth"] > 0.03), key=lambda f: f["snr_pink"]); P, T0, dbl = b["period"], b["t0"], False
        if t == 165184228:      # found at half its true period: only every second predicted event is an eclipse; which one is decided by the TESS data alone
            z = np.load(f"data/lc_fgk/tic{t}.npz"); g = np.isfinite(z["flux"]); m = [np.median(z["flux"][g][np.abs((z["time"][g] - T0 - k*P + P) % (2*P) - P) < 0.2*b["dur"]]) for k in (0, 1)]; T0, P, dbl = T0 + P*int(np.argmin(m)), 2*P, True
        O[str(t)] = dict(period=P, t0=T0, dur=b["dur"], depth=b["depth"], period_doubled=dbl)
    EPH.write_text(json.dumps(O, indent=1))
T = json.loads(EPH.read_text())
arr = lambda s: np.array([float(x) if x.strip() not in ("", "null", "NaN", "nan", "None") else np.nan for x in re.sub(r"[()\[\]]", "", str(s)).split(",")]); R = []
for t, b in T.items():
    d = pd.read_csv(f"data/gaia_dr4/control_tic{t}.csv"); f, tm, n = [], [], []
    for q in d.itertuples(): x, y = arr(q.af_flux), arr(q.af_obs_time); n.append(np.isfinite(x).sum()); f.append(np.nanmedian(x) if n[-1] else np.nan); tm.append(np.nanmean(y) if np.isfinite(y).any() else np.nan)
    f, tm, n = map(np.array, (f, tm, n)); tm = tm + 2455197.5; tm = tm - 1.550519768e-8*(tm - 2443144.5003725) - 2457000; ok = (n >= 6) & (tm > 2456890.5 - 2457000); f, tm = f[ok], tm[ok]; P, T0 = b["period"], b["t0"]
    ph = (tm - T0 + P/2) % P - P/2; out = np.abs(np.abs(ph) - P/4) < P/8; f = f/np.median(f[out]); c = np.abs(ph) < 0.2*b["dur"]; R.append(dict(tic=t, period=round(P, 5), tess_depth_pct=round(100*b["depth"], 1), gaia_n=int(c.sum()), gaia_drop_pct=round(100*(1 - float(np.median(f[c]))), 1), gaia_scatter_pct=round(148.26*float(np.median(np.abs(f[out] - 1))), 1)))
R = pd.DataFrame(R); R.to_csv("results/gaia_control.csv", index=False); print(R.to_string(index=False)); print("eclipse seen by Gaia at the predicted time (drop above 2%):", int((R.gaia_drop_pct > 2).sum()), "of", len(R))
