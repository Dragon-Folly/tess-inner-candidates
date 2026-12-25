"""FGK extension of the survey. Rank every S97-S109 2-min dwarf by the expected number of planets that are below the SPOC threshold (7.1) in the
data SPOC has already searched (S1-S96) but above ours (8.3) once S97-S109 are added, using Kepler-like occurrence rates. Catalogue values only."""
import sys, pathlib, numpy as np, pandas as pd
CAT = pathlib.Path("data/catalogs"); H = pd.read_parquet(CAT/"headers_S97_S109.parquet").set_index("ID"); H = H[~H.index.duplicated()]
S = H[H.Teff.between(4100, 6700) & (H.Tmag < 12) & (H.rad < 1.45) & (H.rad > 0.5) & (H.logg > 4.0)].copy(); pm = np.hypot(S.pmra, S.pmdec)/1000; S["H"] = S.Tmag + 5*np.log10(pm.clip(lower=1e-4)) + 5
sec = {}
for s in range(1, 110):
    for t in set(int(x) for x in (CAT/"curl"/f"S{s}.txt").read_text().split()):
        if t in S.index: sec.setdefault(t, []).append(s)
S["sectors"] = [sec[t] for t in S.index]; S["n_sec"] = S.sectors.str.len(); S["n_new"] = S.sectors.apply(lambda v: sum(s >= 97 for s in v)); S["R"] = S.rad; g = S.logg.clip(4.0, 4.8); S["rho_s"] = (10**g/2.7542e4/S.R).clip(0.25, 6)
F = 4.03e6*69*10**(-0.4*S.Tmag); S["sig1h"] = np.hypot(1e6*np.sqrt((F + 2000)*3600)/(F*3600), 45)
PB = [(1.4, 1, .03, .002), (3.2, 1, .08, .02), (7.1, 1, .12, .06), (12.6, 1, .10, .07)]; y = np.zeros(len(S)); lr = np.log
def area(r1, r2, f1, f2):      # occurrence between radii r1<r2: f1 spread evenly in ln R over 1.0-1.9 Re, f2 over 1.9-3.3 Re
    a = np.clip(np.minimum(r2, 1.9), 1.0, None); b = np.clip(np.maximum(r1, 1.0), None, 1.9); c = np.clip(np.minimum(r2, 3.3), 1.9, None); d = np.clip(np.maximum(r1, 1.9), None, 3.3)
    return f1*np.clip(lr(a/b), 0, None)/lr(1.9) + f2*np.clip(lr(c/d), 0, None)/lr(3.3/1.9)
for P, _, f1, f2 in PB:
    T = 13*(P/365.25)**(1/3)*S.rho_s**(-1/3)*0.8; tr = np.minimum(13/24*2*np.pi/(2*np.pi)*0 + (T/0.8/24)*np.pi/P, 1)   # R*/a from the central duration
    def rlim(n, thr): return S.R*109.1*np.sqrt(thr*S.sig1h/1e6/np.sqrt(T*np.maximum(n, 1e-3)*24.5/P))
    y += tr*area(rlim(S.n_sec, 8.3), rlim(S.n_sec - S.n_new, 7.1), f1, f2)*(S.n_sec*24.5/P >= 3)
S["yield"] = y; S = S.sort_values("yield", ascending=False); toi = pd.read_csv(CAT/"exofop_toi.csv"); S["toi"] = S.index.isin(toi["TIC ID"]); c = S["yield"].cumsum(); print("candidates for the sample:", len(S), "total expected new detections:", round(c.iloc[-1], 1))
for n in (500, 1000, 1500, 2000, 3000, 4000, 6000): x = S.iloc[:n]; print(f"best {n}: expected new {c.iloc[n-1]:.1f}; star-sectors {x.n_sec.sum()}; median T {x.Tmag.median():.1f} Teff {x.Teff.median():.0f} R {x.R.median():.2f} n_sec {x.n_sec.median():.0f} n_new {x.n_new.median():.0f} toi hosts {x.toi.sum()}")
S.assign(sectors=S.sectors.apply(lambda v: " ".join(map(str, v)))).to_csv(CAT/"fgk_sample.csv"); print(S[["Tmag", "Teff", "R", "rho_s", "sig1h", "n_sec", "n_new", "yield", "toi"]].head(12).to_string())
