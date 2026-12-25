"""Survey-wide false-alarm rate: repeat the survey search on scrambled light curves of every star of a sample (all signals found in the real data are masked first).
Each sector is circularly shifted by its own random amount: noise, red noise and gaps are kept, anything that repeats from sector to sector is destroyed.
As in the real search, a signal above the limits is masked and the search repeated (column search_pass), up to three times, or four for M dwarfs.
usage: 44_sample_null.py {FGK|M|TOI} scrambles_per_star workers [CSV with columns tic,k: run only these scrambles] [output file]"""
import os; os.environ["NUMBA_NUM_THREADS"] = "1"
import sys, json, time, pathlib, numpy as np, pandas as pd, multiprocessing as mp
from transitsearch import clean, bls, fastbls, vet
from transitsearch.vet import cuts
name, K, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
CFG = dict(FGK=("data/catalogs/fgk_sample.csv", "data/lc_fgk", "results/fgk", 0.5, 25.0, 0.75, 10/1440, 0.02), M=("data/catalogs/mdwarf_sample.csv", "data/lc_md", "results/mdwarf2", None, 16.0, 0.4, 6/1440, 0.015), TOI=("data/catalogs/toihost_sample.csv", "data/lc_toi", "results/toihost", 0.5, 25.0, 0.75, 10/1440, 0.02))
CSV, LCD, RES, PMIN, PMAX, WIN, BIN, PAD = CFG[name]; NPASS, SDELIM = (4, 8.0) if name == "M" else (3, 7.5); COLS = ["snr_pink", "sde", "period", "n_tr", "snr_wo_best", "dur_ratio", "ms_ter", "ms_pos", "ms_fred", "odd_even_sigma", "f_edge", "depth", "dur"]
def job(a):
    t, ks = a
    try:
        S = job.S; rho = float(S.rho_s[t]); z = np.load(f"{LCD}/tic{t}.npz"); d = dict(time=z["time"], flux=z["flux"], sector=z["sector"], quality=np.zeros(len(z["time"]), "i4")); found = json.load(open(f"{RES}/tic{t}.json"))["found"]
        def intr(x):
            m = np.zeros(len(x), bool)
            for f in found: m |= np.abs(vet.phase_offset(x, f["period"], f["t0"])[0]) < 0.75*f["dur"] + PAD
            return m
        lc = clean.prepare(d, binsize=BIN, window=WIN, mask=intr if found else None, trim=True); keep = ~intr(lc["t"]); base = lc["t"].max() - lc["t"].min(); kw = dict(pmax=PMAX) if PMIN is None else dict(pmin=PMIN, pmax=min(PMAX, base/2.2)); o = []
        for k in ks:
            rng = np.random.default_rng([int(t), 1000 + k]); fs = lc["f"].copy()
            for s in np.unique(lc["sector"]):
                i = np.nonzero((lc["sector"] == s) & keep)[0]
                if len(i): fs[i] = np.roll(fs[i], rng.integers(len(i)))
            kp = keep.copy()
            for it in range(NPASS):
                r = fastbls.fastbls(lc, rho, keep=kp, flux=fs, **kw); sd = bls.sde(r); sc = sd.copy(); c = []
                for _ in range(3):
                    j = int(np.argmax(sc)); v = vet.vet(lc, rho, vet.refine(lc, rho, r["period"][j], keep=kp, flux=fs), keep=kp, flux=fs); v["sde"] = float(sd[j]); c.append(v); sc = np.where(np.abs(r["period"]/r["period"][j] - 1) < 0.01, -np.inf, sc)
                b = max(c, key=lambda x: x["snr_pink"]); o.append([t, k, it + 1] + [float(b.get(q, np.nan) if b.get(q) is not None else np.nan) for q in COLS])
                if b["snr_pink"] < 7 or b["sde"] < SDELIM: break
                kp &= np.abs(vet.phase_offset(lc["t"], b["period"], b["t0"])[0]) >= 0.75*b["dur"] + PAD
        return o
    except Exception as e: return [[t, -1, 0] + [np.nan]*len(COLS)]
def init(): job.S = pd.read_csv(CSV).set_index("ID")
if __name__ == "__main__":
    t0 = time.time(); T = [int(p.stem[3:]) for p in sorted(pathlib.Path(RES).glob("tic*.json"))]; LIM = int(os.environ.get("LIMIT", 0)); T = T[:LIM] if LIM else T; T = [(t, range(K)) for t in T]; OUT = sys.argv[5] if len(sys.argv) > 5 else f"results/null_sample_{name}.parquet"
    if len(sys.argv) > 4: T = [(int(t), g.k.tolist()) for t, g in pd.read_csv(sys.argv[4]).groupby("tic")]
    with mp.get_context("spawn").Pool(W, initializer=init) as p: R = [x for r in p.imap_unordered(job, T, chunksize=4) for x in r]
    d = pd.DataFrame(R, columns=["tic", "k", "search_pass"] + COLS); bad = int((d.k < 0).sum()); d = d[d.k >= 0]; d.to_parquet(OUT); g = d[cuts(d)]; print(f"{name}: {int((d.search_pass == 1).sum())} scrambled light curves of {d.tic.nunique()} stars ({bad} failed) in {time.time()-t0:.0f} s")
    for a, b in ((7, 7.5), (7.5, 8), (7.5, 9), (8, 8.5), (8, 11), (8.3, 12), (10, 12)): print(f"  S/N>{a} SDE>{b}: with cuts {int(((g.snr_pink > a) & (g.sde > b)).sum())}, without cuts {int(((d.snr_pink > a) & (d.sde > b)).sum())}")
