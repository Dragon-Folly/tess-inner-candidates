"""FGK survey worker (shard i of n): same blind iterative BLS + vetting as 12_md_search.py with settings for longer transits: 10-min bins, 0.75-d biweight, P = 0.5-25 d.
A random 25% of the stars also get a scrambled-data null search. usage: 22_fgk_search.py N_STARS LCDIR OUTDIR shard nshards LOG"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, time, pathlib, zlib, numpy as np, pandas as pd
from transitsearch import clean, bls, fastbls, vet
CAT = pathlib.Path("data/catalogs"); N, LCD, OUT = int(sys.argv[1]), pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]); shard, nsh = int(sys.argv[4]), int(sys.argv[5]); LOG = pathlib.Path(sys.argv[6]); PMIN, PMAX, WIN, BIN = 0.5, 25.0, 0.75, 10/1440.
S = pd.read_csv(os.environ.get("SAMPLE", CAT/"fgk_sample.csv")).set_index("ID").iloc[:N]
def load(t):
    z = np.load(LCD/f"tic{t}.npz"); return dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=np.zeros(len(z["time"]), "i4"))
def slim(v): return {k: (round(float(x), 7) if isinstance(x, (float, np.floating)) else x) for k, x in v.items()}
def top(r, sd, lc, rho, keep, flux=None, n=5):
    sc = sd.copy(); o = []
    for _ in range(n):
        j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=keep, flux=flux), keep=keep, flux=flux); v["sde"] = float(sd[j]); o.append(v); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
    return o
def run(t):
    d = load(t); rho = float(S.rho_s[t]); found, log = [], []; t0 = time.time()
    def intr(x):
        m = np.zeros(len(x), bool)
        for f in found: m |= np.abs(vet.phase_offset(x, f["period"], f["t0"])[0]) < 0.75*f["dur"] + 0.02
        return m
    for it in range(3):
        lc = clean.prepare(d, binsize=BIN, window=WIN, mask=intr if found else None, trim=True); keep = ~intr(lc["t"]); base = lc["t"].max() - lc["t"].min()
        r = fastbls.fastbls(lc, rho, pmin=PMIN, pmax=min(PMAX, base/2.2), keep=keep); sd = bls.sde(r); c = top(r, sd, lc, rho, keep); log.append([slim(x) for x in c]); b = max(c[:3], key=lambda x: x["snr_pink"])
        if b["snr_pink"] < 7 or b["sde"] < 7.5: break
        ev = vet.events(lc["t"][keep], lc["f"][keep], lc["sig"][keep], b["period"], b["t0"], b["dur"], BIN, b["beta"]); se = lc["sector"][np.clip(np.searchsorted(lc["t"], ev["tc"]), 0, len(lc["t"]) - 1)]; w = 1/ev["err"]**2
        b["by_sector"] = [[int(s), float(np.sum((w*ev["depth"])[se == s])/w[se == s].sum()), float(w[se == s].sum()**-0.5), int((se == s).sum())] for s in np.unique(se)]; found.append(b)
    out = dict(tic=t, rho=rho, scatter=float(np.median(lc["sig"])*1e6), nsec=int(len(np.unique(lc["sector"]))), npts=len(lc["t"]), found=[slim(x) for x in found], log=log)
    if zlib.crc32(str(t).encode()) % 4 == 0:
        rng = np.random.default_rng(t % 2**32); fs = lc["f"].copy()
        for s in np.unique(lc["sector"]): i = np.nonzero((lc["sector"] == s) & keep)[0]; fs[i] = np.roll(fs[i], rng.integers(len(i))) if len(i) else fs[i]
        r = fastbls.fastbls(lc, rho, pmin=PMIN, pmax=min(PMAX, base/2.2), keep=keep, flux=fs); sd = bls.sde(r); out["null"] = [slim(x) for x in top(r, sd, lc, rho, keep, flux=fs, n=3)]
    out["sec"] = round(time.time() - t0, 1); (OUT/f"tic{t}.json").write_text(json.dumps(out, default=float)); return out
if __name__ == "__main__":
    for t in [int(x) for x in S.index][shard::nsh]:
        if (OUT/f"tic{t}.json").exists(): continue
        while not (LCD/f"tic{t}.npz").exists() and "DOWNLOAD DONE" not in LOG.read_text(): time.sleep(2)
        if not (LCD/f"tic{t}.npz").exists(): print("MISSING", t, flush=True); continue
        try: o = run(t)
        except Exception as e: print("ERR", t, repr(e)[:200], flush=True); continue
        if o["found"]: print(f"TIC {t} T={S.Tmag[t]:.1f} R={S.R[t]:.2f} nsec={o['nsec']} {o['sec']}s | " + " ; ".join(f"P={f['period']:.5f} snr={f['snr_pink']:.1f} sde={f['sde']:.0f} n={f['n_tr']} dep={f['depth']*1e6:.0f} dur={f['dur']*24:.2f}h dr={f['dur_ratio']:.2f} jk={f.get('snr_wo_best', 0):.1f}" for f in o["found"]), flush=True)
    print("SHARD DONE", shard, flush=True)
