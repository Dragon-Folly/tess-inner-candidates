"""Survey worker: blind iterative BLS + vetting of every sample star (shard i of n). A random 25% of stars also get a scrambled-data null search."""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, time, pathlib, zlib, numpy as np, pandas as pd
from transitsearch import clean, bls, fastbls, vet
CAT, LCD, OUT = map(pathlib.Path, sys.argv[1:4]); shard, nsh = int(sys.argv[4]), int(sys.argv[5]); LOG = pathlib.Path(sys.argv[6]); PMAX, WIN, BIN = 16.0, 0.4, 6/1440.
S = pd.read_csv(CAT/"mdwarf_sample.csv").set_index("ID"); S = S[(S.snr_exp > 7) & (S.n_sec >= 2) & (S.n_new/S.n_sec >= 0.15)]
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
        for f in found: m |= np.abs(vet.phase_offset(x, f["period"], f["t0"])[0]) < 0.75*f["dur"] + 0.015
        return m
    for it in range(4):
        lc = clean.prepare(d, binsize=BIN, window=WIN, mask=intr if found else None, trim=True); keep = ~intr(lc["t"])
        r = fastbls.fastbls(lc, rho, pmax=PMAX, keep=keep); sd = bls.sde(r); c = top(r, sd, lc, rho, keep); log.append([slim(x) for x in c]); b = max(c[:3], key=lambda x: x["snr_pink"])
        if b["snr_pink"] < 7 or b["sde"] < 8: break
        ev = vet.events(lc["t"][keep], lc["f"][keep], lc["sig"][keep], b["period"], b["t0"], b["dur"], BIN, b["beta"]); se = lc["sector"][np.clip(np.searchsorted(lc["t"], ev["tc"]), 0, len(lc["t"]) - 1)]; w = 1/ev["err"]**2
        for nm, m in (("old", se < 97), ("new", se >= 97)): b[nm] = [float(np.sum((w*ev["depth"])[m])/w[m].sum()), float(w[m].sum()**-0.5), int(m.sum())] if m.any() else None
        found.append(b)
    out = dict(tic=t, rho=rho, scatter=float(np.median(lc["sig"])*1e6), nsec=int(len(np.unique(lc["sector"]))), npts=len(lc["t"]), found=[slim(x) for x in found], log=log)
    if zlib.crc32(str(t).encode()) % 4 == 0:
        rng = np.random.default_rng(t % 2**32); fs = lc["f"].copy()
        for s in np.unique(lc["sector"]): i = np.nonzero((lc["sector"] == s) & keep)[0]; fs[i] = np.roll(fs[i], rng.integers(len(i))) if len(i) else fs[i]
        r = fastbls.fastbls(lc, rho, pmax=PMAX, keep=keep, flux=fs); sd = bls.sde(r); out["null"] = [slim(x) for x in top(r, sd, lc, rho, keep, flux=fs, n=3)]
    out["sec"] = round(time.time() - t0, 1); (OUT/f"tic{t}.json").write_text(json.dumps(out, default=float)); return out
if __name__ == "__main__":
    for t in [int(x) for x in S.index][shard::nsh]:
        if (OUT/f"tic{t}.json").exists(): continue
        while not (LCD/f"tic{t}.npz").exists() and "DOWNLOAD DONE" not in LOG.read_text(): time.sleep(2)
        if not (LCD/f"tic{t}.npz").exists(): print("MISSING", t, flush=True); continue
        try: o = run(t)
        except Exception as e: print("ERR", t, repr(e)[:200], flush=True); continue
        if o["found"]: print(f"TIC {t} T={S.Tmag[t]:.1f} R={S.R[t]:.2f} nsec={o['nsec']} | " + " ; ".join(f"P={f['period']:.5f} snr={f['snr_pink']:.1f} sde={f['sde']:.0f} n={f['n_tr']} dep={f['depth']*1e6:.0f} dur={f['dur']*24:.2f}h dr={f['dur_ratio']:.2f} jk={f.get('snr_wo_best', 0):.1f} ter={f['ms_ter']:.1f} pos={f['ms_pos']:.1f}" for f in o["found"]), flush=True)
    print("SHARD DONE", shard, flush=True)
