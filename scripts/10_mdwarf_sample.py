"""Sample definition: bright M dwarfs that have 2-min data newer (S97-S109) than any public SPOC multi-sector search, ranked by a-priori sensitivity."""
import sys, pathlib, numpy as np, pandas as pd
CAT = pathlib.Path(sys.argv[1]); H = pd.read_parquet(CAT/"headers_S97_S109.parquet").set_index("ID")
S = H[(H.Teff < 4100) & (H.Tmag < 12.6) & ~(H.rad > 0.68)].copy(); sec = {}
# giants: TIC lists no radius for many of them. Keep a star only if TIC gives a dwarf radius/gravity, or (no radius) its reduced proper motion is that of a dwarf
pm = np.hypot(S.pmra, S.pmdec)/1000; S["H"] = S.Tmag + 5*np.log10(pm.clip(lower=1e-4)) + 5; n0 = len(S)
S = S[(S.rad.notna() & ~(S.logg < 4.3) & (S.H > 7)) | (S.rad.isna() & (S.H > 9))].copy(); print("removed as giants / unknown luminosity class:", n0 - len(S))
for s in range(1, 110):
    for t in set(int(x) for x in (CAT/"curl"/f"S{s}.txt").read_text().split()):
        if t in S.index: sec.setdefault(t, []).append(s)
S["sectors"] = [sec[t] for t in S.index]; S["n_sec"] = S.sectors.str.len(); S["n_new"] = S.sectors.apply(lambda v: sum(s >= 97 for s in v))
# radius fallback from Teff for stars without TIC radius; density from R and logg (TIC masses are tied to these), bounded
rad = S.rad.fillna(pd.Series(np.interp(S.Teff, [2700, 3000, 3200, 3400, 3600, 3800, 4000], [0.13, 0.20, 0.28, 0.38, 0.47, 0.55, 0.61]), index=S.index)); g = S.logg.where(S.logg.between(4.3, 5.4)); mass = rad**1.05; rho = (10**g/2.7542e4/rad).fillna(mass/rad**3).clip(1.5, 60)
F = 4.03e6*69*10**(-0.4*S.Tmag); sig = np.hypot(1e6*np.sqrt((F + 2000)*3600)/(F*3600), 40)
P = 3.0; S["R"] = rad; S["rho_s"] = rho; S["snr_exp"] = (1.25/109.1/rad)**2*1e6/sig*np.sqrt(13*(P/365.25)**(1/3)*rho**(-1/3)*0.8)*np.sqrt(S.n_sec*24.5/P)
S = S.sort_values("snr_exp", ascending=False); S.assign(sectors=S.sectors.apply(lambda x: " ".join(map(str, x)))).to_csv(CAT/"mdwarf_sample.csv")
toi = pd.read_csv(CAT/"toi.csv"); S["toi"] = S.index.isin(toi.tid)
print("cool dwarfs with new sectors:", len(S), "| sectors per star:", S.n_sec.describe()[["min", "25%", "50%", "75%", "max"]].to_dict())
for q in (5, 6, 7, 8, 10, 12, 15): m = S.snr_exp > q; print(f"expected S/N(1.25 Re, 3 d) > {q:2d}: {m.sum():4d} stars, {S.n_sec[m].sum():5d} star-sectors, {S.toi[m].sum():3d} TOI hosts, >=2 sectors: {(m & (S.n_sec >= 2)).sum()}")
