"""Label every FGK detection against all public signal lists (prior_claims.parquet + NASA archive) and rank the unlisted ones. usage: 23_fgk_crossmatch.py RESDIR SAMPLE.csv n_show"""
import sys, json, glob, pathlib, numpy as np, pandas as pd
RES, SAM, NS = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]); S = pd.read_csv(SAM).set_index("ID"); A = pd.read_parquet("data/catalogs/prior_claims.parquet"); ps = pd.read_csv("data/catalogs/ps.csv"); toi = pd.read_csv("data/catalogs/exofop_toi.csv"); rows, nul, n = [], [], 0; fs = glob.glob(str(RES/"tic*.json")); tics = {int(pathlib.Path(f).stem[3:]) for f in fs}; G = dict(tuple(A[A.tic.isin(tics)].groupby("tic")))
def harm(P, Q, tol=0.003):
    for a in range(1, 6):
        for b in range(1, 6):
            if np.gcd(a, b) == 1 and abs(P*a/(Q*b) - 1) < tol/max(a, b)**0.5: return f"{b}:{a}"
def label(t, P):
    o, s = [], S.loc[t]; x = ps[np.hypot((ps.ra - s.ra)*np.cos(np.radians(s.dec)), ps.dec - s.dec)*3600 < 60]
    for nme, q in zip(x.pl_name, x.pl_orbper):
        h = harm(P, q) if q and q > 0 else None
        if h: o.append(f"PLANET {nme}{'' if h == '1:1' else ' '+h}")
    if t in G:
        for src, q, m, nt in zip(G[t].src, G[t].P, G[t].snr, G[t].note):
            h = harm(P, q)
            if h: o.append(f"{src.split()[0]}{'raw' if 'raw' in src else ''}[{nt}{'' if h == '1:1' else ' '+h}]" + (f"={m:.1f}" if m == m else ""))
    return o
for p in fs:
    r = json.load(open(p)); n += 1; t = r["tic"]; s = S.loc[t]
    for k, d in enumerate(r["found"]): rows.append(dict(tic=t, k=k, Tmag=s.Tmag, Teff=s.Teff, R=s.R, nsec=r["nsec"], nnew=s.n_new, scatter=r["scatter"], lab=" ".join(label(t, d["period"])), toi_host=bool((toi["TIC ID"] == t).any()), by_sector=d.get("by_sector"), **{q: v for q, v in d.items() if not isinstance(v, (list, dict))}))
    for d in r.get("null", []): nul.append(dict(tic=t, **{q: v for q, v in d.items() if not isinstance(v, (list, dict))}))
D, N = pd.DataFrame(rows), pd.DataFrame(nul); D["Rp"] = D.R*109.1*np.sqrt(D.depth.clip(lower=0)); D.to_pickle(RES.parent/f"{RES.name}_detections.pkl"); N.to_pickle(RES.parent/f"{RES.name}_null.pkl")
def cuts(x, snr, sd): return (x.snr_pink > snr) & (x.sde > sd) & (x.n_tr >= 3) & (x.snr_wo_best > 0.82*np.sqrt((x.n_tr - 1).clip(lower=0)/x.n_tr.clip(lower=1))*x.snr_pink) & (x.snr_wo_best > 5) & x.dur_ratio.between(0.25, 1.25) & (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink) & ~(x.odd_even_sigma > 3.5) & (x.f_edge < 0.5)
print(f"{n} stars searched; {len(D)} detections on {D.tic.nunique()} stars; null searches {N.tic.nunique()}")
for a, b in ((7, 7.5), (7.5, 8), (8, 8.5), (8.5, 9), (9, 10), (10, 12)): print(f"  S/N>{a} SDE>{b}: real {cuts(D, a, b).sum():4d}, scrambled {cuts(N, a, b).sum():3d}")
C = D[cuts(D, 7.3, 8)].copy(); L = C.lab.str; C["status"] = np.select([L.contains("PLANET"), L.contains("TOI"), L.contains("SPOC"), L.len() > 0], ["planet", "TOI/CTOI", "TCE", "other list"], "NEW"); print(C.status.value_counts().to_dict()); C.to_pickle(RES.parent/f"{RES.name}_candidates.pkl")
for st in ("NEW", "other list", "TCE"):
    print(f"\n--- {st} ---")
    for r in C[(C.status == st) & (C.Rp < 30)].sort_values("snr_pink", ascending=False).head(NS).itertuples():
        bs = " ".join(f"S{a}:{b*1e6:.0f}({b/c:.1f})" for a, b, c, d in (r.by_sector or [])); print(f"TIC {r.tic:<10d} T={r.Tmag:4.1f} Te={r.Teff:.0f} R={r.R:.2f} ns={r.nsec:2d}/{r.nnew} P={r.period:9.5f} snr={r.snr_pink:5.1f} sde={r.sde:4.1f} n={r.n_tr:4d} dep={r.depth*1e6:5.0f} Rp={r.Rp:4.1f} dur={r.dur*24:4.2f}h dr={r.dur_ratio:.2f} jk={r.snr_wo_best:4.1f} oe={r.odd_even_sigma:3.1f} s05={r.sec05_sigma:4.1f} ter={r.ms_ter:3.1f} pos={r.ms_pos:3.1f} chi={r.chi2_p:.2f} {bs} {'TOIhost ' if r.toi_host else ''}{r.lab[:110]}")
