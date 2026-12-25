"""One row per searched star: size of its data set and the strongest peak of its first search, whether or not it passed the cuts. Writes results/survey_stars.csv."""
import json, glob, numpy as np, pandas as pd
R = []
for smp, d in (("FGK dwarf", "fgk"), ("M dwarf", "mdwarf2"), ("TOI host", "toihost")):
    for f in sorted(glob.glob(f"results/{d}/tic*.json")):
        j = json.load(open(f)); c = j["log"][0] if j["log"] else []; b = max(c, key=lambda v: v["snr_pink"]) if c else {}
        R.append([smp, j["tic"], j["nsec"], j["npts"], round(j["scatter"], 1)] + ([b["period"], b["t0"], round(b["dur"]*24, 2), round(b["depth"]*1e6, 1), round(b["snr_pink"], 2), round(b["sde"], 2), b["n_tr"]] if b else [np.nan]*7) + [len(j["found"])])
D = pd.DataFrame(R, columns=["sample", "tic", "sectors", "points", "scatter_ppm", "period_d", "t0_btjd", "duration_h", "depth_ppm", "snr", "sde", "transits", "signals_accepted"]); D.to_csv("results/survey_stars.csv", index=False); print(len(D), "rows,", D.tic.nunique(), "stars,", int((D.signals_accepted > 0).sum()), "with accepted signals")
print(D[D.tic.isin([63698669, 146282666])].to_string())
