"""Objective shortlist of unlisted, small-planet-like SPOC TCEs + stellar parameters (TIC v8.2), Exoplanet Archive cross-match and ephemeris matching against neighbours."""
import sys, json, pathlib, numpy as np, pandas as pd, urllib.request, urllib.parse, concurrent.futures as cf
CAT = pathlib.Path(sys.argv[1]); o = pd.read_csv(CAT/"tce_persistent.csv"); toi = pd.read_csv(CAT/"toi.csv"); A = pd.read_parquet(CAT/"tce_all_multi.parquet")
o["sig"] = o.off/o.eoff.clip(lower=2.5)
c = o[(o.Rp < 4.5) & (o.SES/o.MES < 0.72) & (o.rob > 6.5) & (o.sig < 3) & (o.oe < 9) & (o.ws < 0.6*o.MES) & o.dr.between(0.3, 1.2) & (o.P > 0.8) & (o.n >= 4) & (o.Teff < 7000)].copy()
print("shortlist:", len(c))
def mast(tics):
    req = {"service": "Mast.Catalogs.Filtered.Tic", "format": "json", "params": {"columns": "ID,ra,dec,Tmag,Teff,rad,mass,logg,rho,d,contratio,lumclass,disposition,duplicate_id,GAIA,TWOMASS,HIP,TYC,eclat,numcont", "filters": [{"paramName": "ID", "values": [str(t) for t in tics]}]}}
    r = urllib.request.Request("https://mast.stsci.edu/api/v0/invoke", data=urllib.parse.urlencode({"request": json.dumps(req)}).encode(), headers={"User-Agent": "transit-search/1.0"})
    return pd.DataFrame(json.loads(urllib.request.urlopen(r, timeout=90).read())["data"])
tics = sorted(c.tic.unique()); T = pd.concat([mast(tics[i:i+60]) for i in range(0, len(tics), 60)]); T["ID"] = T.ID.astype("int64"); T = T.set_index("ID"); T.to_csv(CAT/"shortlist_tic.csv")
q = "select pl_name,hostname,tic_id,pl_orbper,ra,dec from ps where default_flag=1"
ps = pd.read_csv("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"})); ps.to_csv(CAT/"ps.csv", index=False)
def sep(ra1, de1, ra2, de2): return np.hypot((ra1 - ra2)*np.cos(np.radians(de1)), de1 - de2)*3600
rows = []
for r in c.itertuples():
    s = T.loc[r.tic]; near = toi[sep(s.ra, s.dec, toi.ra, toi.dec) < 300]; nt = " ".join(f"{a}[{d},{p:.3f}d,{x:.0f}as]" for a, d, p, x in zip(near.toi, near.tfopwg_disp, near.pl_orbper, sep(s.ra, s.dec, near.ra, near.dec)))
    np_ = ps[sep(s.ra, s.dec, ps.ra, ps.dec) < 60]; pn = " ".join(f"{a}({p:.3f}d)" for a, p in zip(np_.pl_name, np_.pl_orbper))
    # other TCEs of the same star, and other stars whose TCEs share the ephemeris (possible common contaminant)
    same = A[(A.ticid == r.tic) & (np.abs(A.tce_period/r.P - 1) > 0.002)]; ot = ",".join(f"{p:.3f}({m:.0f})" for p, m in same.groupby(same.tce_period.round(2)).tce_max_mult_ev.max().sort_values(ascending=False).head(4).items())
    m = A[(A.ticid != r.tic) & (np.abs(A.tce_period/r.P - 1) < 0.0003)]; em = m.ticid.unique()[:6]
    rows.append(dict(tic=r.tic, plnt=r.plnt, P=r.P, n=r.n, dep=r.dep, dur=r.dur, dr=r.dr, Rp=r.Rp, MES=r.MES, SES=r.SES, rob=r.rob, sig=r.sig, ws=r.ws, nrun=r.nrun, run=r.run, hist=r.hist, Tmag=s.Tmag, Teff=s.Teff, rad=s.rad, mass=s.mass, logg=s.logg, d=s.d, contam=s.contratio, disp=s.disposition, ra=s.ra, dec=s.dec, eclat=s.eclat, near_toi=nt, planets=pn, other_tce=ot, ephem_match=",".join(map(str, em))))
R = pd.DataFrame(rows); R.to_csv(CAT/"shortlist.csv", index=False)
for r in R.sort_values(["nrun", "MES"], ascending=False).itertuples():
    print(f"{r.tic:>10d}#{r.plnt:.0f} P={r.P:8.4f} n={r.n:3.0f} {r.dep:5.0f}ppm {r.dur:4.1f}h dr={r.dr:.2f} Rp={r.Rp:3.1f} MES={r.MES:4.1f}/{r.SES:4.1f} off={r.sig:3.1f}s ws={r.ws:3.1f} | T={r.Tmag:4.1f} Te={r.Teff:.0f} R={r.rad:.2f} d={r.d:.0f} cont={r.contam:.2f} | {r.hist[:48]} | {r.near_toi[:70]} | {r.planets[:40]} | oth {r.other_tce[:40]} | eph {r.ephem_match[:40]}")
