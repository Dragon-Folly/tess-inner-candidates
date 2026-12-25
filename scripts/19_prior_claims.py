"""One table of every publicly reported periodic signal we could find, to test novelty by ephemeris instead of by name.
Sources: SPOC TCEs, TOI + CTOI lists, NASA composite planet table, eumemic/exoplanets (all tables), Tschudi (arXiv:2607.23781), Faschian (arXiv:2612.26493), Aidenn8, samzuzcala."""
import re, pathlib, numpy as np, pandas as pd
C, X = pathlib.Path("data/catalogs"), pathlib.Path("data/external"); L = []
def add(src, tic, P, t0=np.nan, snr=np.nan, sde=np.nan, note=""):
    d = pd.DataFrame(dict(tic=pd.to_numeric(pd.Series(np.asarray(tic)), errors="coerce"), P=pd.to_numeric(pd.Series(np.asarray(P)), errors="coerce"))); d["t0"] = np.asarray(t0, float) if np.ndim(t0) else t0; d["snr"] = np.asarray(snr, float) if np.ndim(snr) else snr; d["sde"] = np.asarray(sde, float) if np.ndim(sde) else sde; d["src"] = src; d["note"] = np.asarray(note) if np.ndim(note) else note; d = d.dropna(subset=["tic", "P"]); d["tic"] = d.tic.astype("int64"); L.append(d[d.P > 0]); print(f"  {src:28s} {len(d):7d}")
A = pd.read_parquet(C/"tce_all.parquet"); add("SPOC TCE", A.ticid, A.tce_period, A.tce_time0bt, A.tce_max_mult_ev, note=A.run)
t = pd.read_csv(C/"exofop_toi.csv"); add("TOI", t["TIC ID"], t["Period (days)"], t["Epoch (BJD)"] - 2457000, t["Planet SNR"], note=t.TOI.astype(str)); t = pd.read_csv(C/"ctoi.csv"); add("CTOI", t["TIC ID"], t["Period (days)"], note=t.CTOI.astype(str))
for f in ("all_signals", "all_signals_toi_hosts", "all_signals_tce", "all_signals_long", "all_signals_long_toi_hosts", "all_signals_faint_t1", "all_signals_faint_t2"):
    e = pd.read_csv(X/f"eumemic/{f}.csv.gz", low_memory=False); z = e.t0.astype(float); add("eumemic raw", e.tic, e.period, np.where(z > 2450000, z - 2457000, z), e.snr, e.sde, note=f)
e = pd.read_csv(X/"eumemic/candidates_allsky.csv", low_memory=False); add("eumemic candidate", e.TIC, e.P_d, e.T0_BJD - 2457000, e.MES)
e = pd.read_csv(X/"faschian/candidates.csv"); add("Faschian 2612.26493", e.TIC, e.P_d, e.T0_BJD - 2457000, e.SNR)
r = [l for l in (X/"tschudi/tab6.txt").read_text().split("\n") if re.match(r"^TOI-", l)]; add("Tschudi tab6", [l[12:21] for l in r], [l[32:41] for l in r], [float(l[62:72]) for l in r], note=[l[:11].strip() for l in r])
r = [l for l in (X/"tschudi/tabB1.txt").read_text().split("\n") if re.match(r"^\d+\.\d\d\s+\d+", l)]; add("Tschudi tabB1", [l.split()[1] for l in r], [l.split()[3] for l in r], note=[l.split()[0] for l in r])
e = pd.read_csv(X/"gh/aidenn8_all_signals.csv", low_memory=False); add("Aidenn8", e.tic, e.period, e.t0_btjd, e.snr_bls, e.sde, note=e.verdict.astype(str)); e = pd.read_csv(X/"gh/samz_candidates.csv"); add("samzuzcala", e.tic, e.period_d, e.epoch_bjd_tdb - 2457000)
D = pd.concat(L, ignore_index=True); D.to_parquet(C/"prior_claims.parquet"); print(len(D), "signals on", D.tic.nunique(), "stars")
