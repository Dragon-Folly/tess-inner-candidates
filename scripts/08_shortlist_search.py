"""Blind BLS on the shortlist + test of the published SPOC ephemeris, including sectors the SPOC run never used (hold-out)."""
import sys, json, time, pathlib, numpy as np, pandas as pd
from transitsearch import io, clean, bls, vet
CAT, LCD, OUT = map(pathlib.Path, sys.argv[1:4]); OUT.mkdir(parents=True, exist_ok=True); only = [int(x) for x in sys.argv[4:]]
R = pd.read_csv(CAT/"shortlist.csv"); T = pd.read_csv(CAT/"shortlist_tic.csv").set_index("ID"); A = pd.read_parquet(CAT/"tce_all_multi.parquet"); toi = pd.read_csv(CAT/"toi.csv")
LAST = {"01-96": 96, "14-86": 86, "02-72": 72, "14-78": 78, "01-69": 69, "01-92": 92}
def density(s):
    if s.rad > 0 and s.mass > 0: return float(s.mass/s.rad**3)
    if s.Teff < 4000: return 6.0
    return 1.0
def weighted(ev, m):
    if m.sum() == 0: return np.nan, np.nan
    w = 1/ev["err"][m]**2; return float(np.sum(w*ev["depth"][m])/w.sum()), float(w.sum()**-0.5)
def run(r):
    tic = int(r.tic); d, meta = io.load_star(tic, LCD); s = T.loc[tic]; rho = density(s); bs = (10 if rho > 3 else 15)/1440; win = float(np.clip(3*clean.tdur_max(40, rho), 0.5, 1.0))
    k = A[(A.ticid == tic) & (A.run == r.run) & (np.abs(A.tce_period/r.P - 1) < 1e-4)].iloc[0]; spoc = dict(period=float(k.tce_period), t0=float(k.tce_time0bt), dur=float(k.tce_duration)/24, depth=float(k.tce_depth)*1e-6)
    kn = [(x.toi, x.pl_orbper) for x in toi[toi.tid == tic].itertuples()]
    lc = clean.prepare(d, binsize=bs, window=win); found = []; t0 = time.time(); log = []
    for it in range(4):
        keep = np.ones(len(lc["t"]), bool)
        for f in found: keep &= np.abs(vet.phase_offset(lc["t"], f["period"], f["t0"])[0]) > 0.75*f["dur"] + 0.02
        b = bls.bls(lc, rho, keep=keep); sd = bls.sde(b); sc = sd.copy(); c = []
        for _ in range(5):
            j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, b["period"][j], keep=keep), keep=keep); v["sde"] = float(sd[j]); c.append(v); sc = np.where(np.abs(b["period"]/b["period"][j] - 1) < 0.01, -np.inf, sc)
        best = max(c[:3], key=lambda x: x["snr_pink"]); log.append([{q: x[q] for q in ("period", "snr_pink", "sde", "depth", "dur", "n_tr")} for x in c])
        if best["snr_pink"] < 6 or best["sde"] < 6: break
        found.append(best)
    # local evaluation at the SPOC ephemeris
    ev = vet.events(lc["t"], lc["f"], lc["sig"], spoc["period"], spoc["t0"], spoc["dur"], bs, vet.red_noise(lc["t"], lc["f"], lc["sig"], spoc["dur"], bs)); sec = np.array([lc["sector"][np.argmin(np.abs(lc["t"] - x))] for x in ev["tc"]])
    per = {int(q): weighted(ev, sec == q) for q in np.unique(sec)}; new = sec > LAST[r.run]; old = ~new
    ref = vet.vet(lc, rho, vet.refine(lc, rho, spoc["period"]))
    out = dict(tic=tic, spoc=spoc, run=r.run, found=found, log=log, per_sector=per, old=weighted(ev, old), new=weighted(ev, new), n_new=int(new.sum()), n_old=int(old.sum()), refined=ref, rho=rho, el=time.time() - t0, scatter=float(np.median(lc["sig"])*1e6))
    (OUT/f"tic{tic}.json").write_text(json.dumps(out, default=float)); return out, kn
if __name__ == "__main__":
    S = json.loads((CAT/"shortlist_sectors.json").read_text())
    for r in R[R.tic.isin([int(t) for t in S])].sort_values("MES", ascending=False).itertuples():
        if only and r.tic not in only: continue
        try: o, kn = run(r)
        except Exception as e: import traceback; print("ERR", r.tic, repr(e)[:200], traceback.format_exc()[-300:]); continue
        f = " ; ".join(f"{x['period']:.4f}d snr={x['snr_pink']:.1f} sde={x['sde']:.0f} n={x['n_tr']}{'  <== SPOC signal' if abs(x['period']/r.P-1)<0.002 else ''}" for x in o["found"]) or "none"
        q = o["refined"]; a, b = o["old"], o["new"]
        print(f"TIC {r.tic} (T={r.Tmag:.1f}, {r.Teff:.0f} K, TOIs {kn}) SPOC P={r.P:.4f} {r.dep:.0f}ppm MES={r.MES:.1f} | BLIND: {f} | at SPOC ephemeris: snr={q['snr_pink']:.1f} wo_best={q.get('snr_wo_best', 0):.1f} dep={q['depth']*1e6:.0f} oe={q.get('odd_even_sigma', 0):.1f}s sec05={q.get('sec05_sigma', 0):.1f}s chi2p={q.get('chi2_p', 0):.2f} | old {a[0]*1e6:.0f}+-{a[1]*1e6:.0f} (n={o['n_old']})  HOLD-OUT {b[0]*1e6:.0f}+-{b[1]*1e6:.0f} (n={o['n_new']}) = {b[0]/b[1] if b[1] == b[1] else float('nan'):.1f} sigma [{o['el']:.0f}s]", flush=True)
