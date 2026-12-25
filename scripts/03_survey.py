"""Blind iterative BLS search of all downloaded hosts + a scrambled-sector null search. One JSON per star."""
import sys, json, time, pathlib, numpy as np, pandas as pd
from transitsearch import io, clean, bls, vet
cat, lcd, out = map(pathlib.Path, sys.argv[1:4]); out.mkdir(parents=True, exist_ok=True); only = [int(x) for x in sys.argv[4:]]
H = pd.read_csv(cat/"hosts_ranked.csv").set_index("tid"); TOI = pd.read_csv(cat/"toi.csv"); PMAX = 40.0
def known(tic):
    return [dict(toi=float(r.toi), disp=r.tfopwg_disp, P=float(r.pl_orbper), t0=float(r.pl_tranmid) - 2457000, dur=float(r.pl_trandurh)/24, dep=float(r.pl_trandep), eP=float(r.pl_orbpererr1) if r.pl_orbpererr1 == r.pl_orbpererr1 else 0.0,
                 rp=float(r.pl_rade)) for r in TOI[TOI.tid == tic].itertuples()]
def match(s, kn, tol=0.004):
    for k in kn:
        if not k["P"] > 0: continue
        for a in (1, 2, 3, 4, 5):
            for b in (1, 2, 3, 4, 5):
                if np.gcd(a, b) == 1 and abs(s["period"]*a/(k["P"]*b) - 1) < tol*0.5/max(a, b)**0.5: return dict(toi=k["toi"], ratio=f"{b}:{a}", disp=k["disp"])
    return None
def peaks(r, sd, n=8, w=0.01):
    s = r["snr"].copy(); o = []
    score = sd*1.0
    for _ in range(n):
        k = int(np.argmax(score)); o.append(k); score = np.where(np.abs(r["period"]/r["period"][k] - 1) < w, -np.inf, score)
    return o
def run(tic):
    d, meta = io.load_star(tic, lcd); h = H.loc[tic]; rho = float(h.rho); win = float(np.clip(3*clean.tdur_max(PMAX, rho), 0.5, 1.0)); bs = (10 if rho > 3 else 15)/1440
    kn = known(tic); longp = [k for k in kn if not k["P"] <= PMAX]; found = []; res = dict(tic=tic, toi=h.toi, rho=rho, window=win, binsize=bs*1440, n_sec=int(h.n_sec), known=kn, runs=[])
    def intransit(t, sigs, pad=0.75):
        m = np.zeros(len(t), bool)
        for s in sigs: x, _ = vet.phase_offset(t, s["period"], s["t0"]); m |= np.abs(x) < pad*s["dur"] + 0.02
        for k in longp:                                                    # catalogued signals beyond the search range are masked from the outset
            if not (k["P"] > 0 and np.isfinite(k["t0"])): 
                if np.isfinite(k["t0"]): m |= np.abs(t - k["t0"]) < 1.0*k["dur"]
                continue
            x, e = vet.phase_offset(t, k["P"], k["t0"]); m |= np.abs(x) < 0.75*k["dur"] + 0.02 + np.minimum(3*k["eP"]*np.abs(e), 0.5)
        return m
    for it in range(7):
        lc = clean.prepare(d, binsize=bs, window=win, mask=(lambda t: intransit(t, found)) if (found or longp) else None)
        keep = ~intransit(lc["t"], found); t0 = time.time(); r = bls.bls(lc, rho, pmax=PMAX, keep=keep); sd = bls.sde(r); el = time.time() - t0; cands = []
        for k in peaks(r, sd):
            s = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][k], keep=keep), keep=keep); s["sde"] = float(sd[k]); s["match"] = match(s, kn); cands.append(s)
        res["runs"].append(dict(it=it, sec=round(el, 1), nfreq=len(sd), npts=int(keep.sum()), cands=cands)); c = max(cands[:3], key=lambda s: s["snr_pink"])
        if c["snr_pink"] < 7.0 or c["sde"] < 7: break
        found.append(c)
    rng = np.random.default_rng(tic % 2**32); fs = lc["f"].copy()
    for s in np.unique(lc["sector"]): i = np.nonzero((lc["sector"] == s) & keep)[0]; fs[i] = np.roll(fs[i], rng.integers(len(i)))
    r = bls.bls(lc, rho, pmax=PMAX, keep=keep, flux=fs); sd = bls.sde(r); nul = []
    for k in peaks(r, sd, n=4): s = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][k], keep=keep, flux=fs), keep=keep, flux=fs); s["sde"] = float(sd[k]); nul.append(s)
    res["null"] = nul; res["detections"] = found; res["scatter"] = float(np.median(lc["sig"])*1e6)
    (out/f"tic{tic}.json").write_text(json.dumps(res, default=float)); return res
if __name__ == "__main__":
    tics = only or [int(f.stem[3:]) for f in lcd.glob("tic*.npz") if ".tmp" not in f.name]; tics = sorted(tics, key=lambda x: -H.loc[x].snr2re); t00 = time.time()
    for n, tic in enumerate(tics):
        if (out/f"tic{tic}.json").exists() and not only: continue
        try: R = run(tic)
        except Exception as e: import traceback; print(f"ERROR tic {tic}: {e!r}\n{traceback.format_exc()}", flush=True); continue
        det = "; ".join(f"P={s['period']:.4f} snr={s['snr_pink']:.1f} sde={s['sde']:.0f} n={s['n_tr']} [{('TOI-%s %s' % (s['match']['toi'], s['match']['ratio'])) if s['match'] else 'NEW?'}]" for s in R["detections"]) or "none"
        l = max(R["runs"][-1]["cands"], key=lambda s: s["snr_pink"])
        print(f"[{n+1}/{len(tics)} {time.time()-t00:.0f}s] TOI-{R['toi']} rms={R['scatter']:.0f} known={[round(k['P'],3) for k in R['known']]} DET: {det} | best residual P={l['period']:.4f} snr={l['snr_pink']:.1f} sde={l['sde']:.1f} | null max snr={max(s['snr_pink'] for s in R['null']):.1f} sde={max(s['sde'] for s in R['null']):.1f}", flush=True)
    print("DONE", flush=True)
