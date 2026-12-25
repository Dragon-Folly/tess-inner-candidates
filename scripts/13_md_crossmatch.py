"""Label every survey detection: known planet / TOI / CTOI / SPOC TCE (multi- or single-sector) / unlisted, and rank the unlisted ones."""
import sys, json, glob, pathlib, numpy as np, pandas as pd, concurrent.futures as cf
CAT, RES = map(pathlib.Path, sys.argv[1:3]); f = CAT/"tce_all.parquet"
if not f.exists():
    use = ["ticid", "tce_period", "tce_time0bt", "tce_duration", "tce_depth", "tce_max_mult_ev", "sectors"]
    def rd(p): d = pd.read_csv(p, comment="#", usecols=lambda c: c in use, low_memory=False); d["file"] = p.name; return d
    with cf.ThreadPoolExecutor(6) as ex: A = pd.concat(list(ex.map(rd, sorted((CAT/"tce").glob("*.csv")))), ignore_index=True)
    for c in use[:-1]: A[c] = pd.to_numeric(A[c], errors="coerce")
    A["run"] = A.file.str.extract(r"s(\d{4}-s\d{4})")[0].str.replace("-s", "-"); A.drop(columns=["file"]).to_parquet(f)
A = pd.read_parquet(f); toi = pd.read_csv(CAT/"exofop_toi.csv"); ct = pd.read_csv(CAT/"ctoi.csv"); S = pd.read_csv(CAT/"mdwarf_sample.csv").set_index("ID"); G = dict(tuple(A.groupby("ticid"))); ps = pd.read_csv(CAT/"ps.csv")
def harm(P, Q, tol=0.003):
    if not (Q and Q > 0): return None
    for a in range(1, 6):
        for b in range(1, 6):
            if np.gcd(a, b) == 1 and abs(P*a/(Q*b) - 1) < tol/max(a, b)**0.5: return f"{b}:{a}"
def label(t, P):
    o = []
    x = toi[toi["TIC ID"] == t]
    for n, q, d in zip(x.TOI, x["Period (days)"], x["TFOPWG Disposition"]):
        h = harm(P, q)
        if h: o.append(f"TOI-{n}({d}){'' if h == '1:1' else ' '+h}")
    x = ct[ct["TIC ID"] == t]
    for n, q in zip(x.CTOI, x["Period (days)"]):
        h = harm(P, q)
        if h: o.append(f"CTOI-{n}{'' if h == '1:1' else ' '+h}")
    s = S.loc[t]; x = ps[np.hypot((ps.ra - s.ra)*np.cos(np.radians(s.dec)), ps.dec - s.dec)*3600 < 60]
    for n, q in zip(x.pl_name, x.pl_orbper):
        h = harm(P, q)
        if h: o.append(f"PLANET {n}{'' if h == '1:1' else ' '+h}")
    if t in G:
        g = G[t]
        for r, q, m in zip(g.run, g.tce_period, g.tce_max_mult_ev):
            h = harm(P, q)
            if h: o.append(f"TCE[{r}{'' if h == '1:1' else ' '+h}]={m:.1f}")
    return o
rows, nul, nstar = [], [], 0
for p in glob.glob(str(RES/"tic*.json")):
    r = json.load(open(p)); nstar += 1; t = r["tic"]; s = S.loc[t]
    for k, d in enumerate(r["found"]): rows.append(dict(tic=t, k=k, Tmag=s.Tmag, Teff=s.Teff, R=s.R, nsec=r["nsec"], nnew=s.n_new, scatter=r["scatter"], lab=" ".join(label(t, d["period"])), toi_host=bool((toi["TIC ID"] == t).any()), **{q: v for q, v in d.items() if not isinstance(v, (list, dict)) and q not in ("old", "new", "slices")}, old=d.get("old"), new=d.get("new"), slices=d.get("slices")))
    for d in r.get("null", []): nul.append(dict(tic=t, **{q: v for q, v in d.items() if not isinstance(v, (list, dict))}))
D = pd.DataFrame(rows); N = pd.DataFrame(nul); D["Rp"] = D.R*109.1*np.sqrt(D.depth.clip(lower=0)); D.to_pickle(RES.parent/"md_detections.pkl"); N.to_pickle(RES.parent/"md_null.pkl")
# quality cuts, applied identically to real and scrambled searches
def cuts(x, snr, sd): return (x.snr_pink > snr) & (x.sde > sd) & (x.n_tr >= 3) & (x.snr_wo_best > 0.7*x.snr_pink) & (x.snr_wo_best > 5.5) & x.dur_ratio.between(0.25, 1.25) & (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink) & ~(x.odd_even_sigma > 3.5) & (x.f_edge < 0.5)
print(f"{nstar} stars searched; {len(D)} detections on {D.tic.nunique()} stars; null searches: {N.tic.nunique()}")
for a, b in ((7, 8), (7.5, 9), (8, 10), (8.5, 11), (9, 12)): print(f"  S/N>{a} SDE>{b}: real {cuts(D, a, b).sum():4d}, scrambled {cuts(N, a, b).sum():3d}")
C = D[cuts(D, 7, 8.5)].copy(); C["status"] = np.where(C.lab.str.contains("PLANET"), "planet", np.where(C.lab.str.contains("TOI"), "TOI/CTOI", np.where(C.lab.str.contains("TCE"), "TCE", "NEW"))); print(C.status.value_counts().to_dict())
C.to_pickle(RES.parent/"md_candidates.pkl")
for st in ("NEW", "TCE"):
    print(f"\n--- {st} ---")
    for r in C[C.status == st].sort_values("snr_pink", ascending=False).head(int(sys.argv[3]) if len(sys.argv) > 3 else 45).itertuples():
        on = lambda v: f"{v[0]*1e6:.0f}+-{v[1]*1e6:.0f}({v[2]})" if isinstance(v, list) else "-"
        print(f"TIC {r.tic:<10d} T={r.Tmag:4.1f} Te={r.Teff:.0f} R={r.R:.2f} ns={r.nsec:2d} P={r.period:9.5f} snr={r.snr_pink:5.1f} sde={r.sde:4.1f} n={r.n_tr:4d} dep={r.depth*1e6:5.0f} Rp={r.Rp:4.1f} dur={r.dur*24:4.2f}h dr={r.dur_ratio:.2f} jk={r.snr_wo_best:4.1f} oe={r.odd_even_sigma:3.1f} s05={r.sec05_sigma:4.1f} ter={r.ms_ter:3.1f} pos={r.ms_pos:3.1f} chi={r.chi2_p:.2f} old={on(r.old)} new={on(r.new)} {'TOIhost ' if r.toi_host else ''}{r.lab[:80]}")
