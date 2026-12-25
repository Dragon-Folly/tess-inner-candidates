"""Survey-wide false-alarm rate: repeat the survey search on scrambled light curves of every star of a sample (all signals found in the real data are masked first).
Each sector is circularly shifted by its own random amount: noise, red noise and gaps are kept, anything that repeats from sector to sector is destroyed.
usage: 44_sample_null.py {FGK|M|TOI} scrambles_per_star workers"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, time, pathlib, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import clean, bls, fastbls, vet
name, K, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
CFG = dict(FGK=("data/catalogs/fgk_sample.csv", "data/lc_fgk", "results/fgk", 0.5, 25.0, 0.75, 10/1440, 0.02), M=("data/catalogs/mdwarf_sample.csv", "data/lc_md", "results/mdwarf2", None, 16.0, 0.4, 6/1440, 0.015), TOI=("data/catalogs/toihost_sample.csv", "data/lc_toi", "results/toihost", 0.5, 25.0, 0.75, 10/1440, 0.02))
CSV, LCD, RES, PMIN, PMAX, WIN, BIN, PAD = CFG[name]; COLS = ["snr_pink", "sde", "period", "n_tr", "snr_wo_best", "dur_ratio", "ms_ter", "ms_pos", "ms_fred", "odd_even_sigma", "f_edge", "depth", "dur"]
def job(t):
    try:
        S = job.S; rho = float(S.rho_s[t]); z = np.load(f"{LCD}/tic{t}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=np.zeros(len(z["time"]), "i4")); found = json.load(open(f"{RES}/tic{t}.json"))["found"]
        def intr(x):
            m = np.zeros(len(x), bool)
            for f in found: m |= np.abs(vet.phase_offset(x, f["period"], f["t0"])[0]) < 0.75*f["dur"] + PAD
            return m
        lc = clean.prepare(d, binsize=BIN, window=WIN, mask=intr if found else None, trim=True); keep = ~intr(lc["t"]); base = lc["t"].max() - lc["t"].min(); kw = dict(pmax=PMAX) if PMIN is None else dict(pmin=PMIN, pmax=min(PMAX, base/2.2)); o = []
        for k in range(K):
            rng = np.random.default_rng([int(t), 1000 + k]); fs = lc["f"].copy()
            for s in np.unique(lc["sector"]):
                i = np.nonzero((lc["sector"] == s) & keep)[0]
                if len(i): fs[i] = np.roll(fs[i], rng.integers(len(i)))
            r = fastbls.fastbls(lc, rho, keep=keep, flux=fs, **kw); sd = bls.sde(r); sc = sd.copy(); c = []
            for _ in range(3):
                j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=keep, flux=fs), keep=keep, flux=fs); v["sde"] = float(sd[j]); c.append(v); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
            b = max(c, key=lambda x: x["snr_pink"]); o.append([t, k] + [float(b.get(q, np.nan) if b.get(q) is not None else np.nan) for q in COLS])
        return o
    except Exception as e: return [[t, -1] + [np.nan]*len(COLS)]
def init(): job.S = pd.read_csv(CSV).set_index("ID")
def cuts(x): return (x.n_tr >= 3) & (x.snr_wo_best > 0.82*np.sqrt((x.n_tr - 1).clip(lower=0)/x.n_tr.clip(lower=1))*x.snr_pink) & (x.snr_wo_best > 5) & x.dur_ratio.between(0.25, 1.25) & (x.ms_ter/x.ms_fred < 0.62*x.snr_pink) & (x.ms_pos/x.ms_fred < 0.75*x.snr_pink) & ~(x.odd_even_sigma > 3.5) & (x.f_edge < 0.5)
if __name__ == "__main__":
    t0 = time.time(); T = [int(p.stem[3:]) for p in sorted(pathlib.Path(RES).glob("tic*.json"))]; LIM = int(os.environ.get("LIMIT", 0)); T = T[:LIM] if LIM else T
    with mp.get_context("spawn").Pool(W, initializer=init) as p: R = [x for r in p.imap_unordered(job, T, chunksize=4) for x in r]
    d = pd.DataFrame(R, columns=["tic", "k"] + COLS); bad = int((d.k < 0).sum()); d = d[d.k >= 0]; d.to_parquet(f"results/null_sample_{name}.parquet"); g = d[cuts(d)]; print(f"{name}: {len(d)} scrambled light curves of {d.tic.nunique()} stars ({bad} failed) in {time.time()-t0:.0f} s")
    for a, b in ((7, 7.5), (7.5, 8), (7.5, 9), (8, 8.5), (8, 11), (8.3, 12), (10, 12)): print(f"  S/N>{a} SDE>{b}: with cuts {int(((g.snr_pink > a) & (g.sde > b)).sum())}, without cuts {int(((d.snr_pink > a) & (d.sde > b)).sum())}")
