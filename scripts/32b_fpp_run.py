"""TRICERATOPS false-positive probabilities (run with .venv-tri). usage: 32b_fpp_run.py {1892|4298} {b|c} nruns seed0 [nocc]"""
import sys, json, warnings, numpy as np, pathlib, time; warnings.filterwarnings("ignore")
import triceratops.triceratops as tr
from astropy.io import fits
# TESScut can block for a long time on recent sectors, and only the image and its WCS are needed: use the SPOC target pixel files that are already on disk
class _Cut:
    def __init__(self, sector): self.s = sector
    def download_all(self, **k):
        h = fits.open(f"data/tpf/tic{TIC}_s{self.s:04d}_tp.fits"); h[1].header["1CRV4P"], h[1].header["2CRV4P"] = h[1].header["1CRV5P"], h[1].header["2CRV5P"]; return [type("C", (), {"hdu": h})()]
tr.lightkurve.search_tesscut = lambda target, sector: _Cut(int(sector))
key, sig, nrun, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); CC = len(sys.argv) < 6; d = json.load(open(f"data/target/fpp_input_{key}.json")); TIC = d['tic']; q = d[sig]; np.random.seed(seed); T = tr.target(ID=d["tic"], sectors=np.array(d["sectors"])); aps = [np.array(a) for a in d["aps"]]
# TRICERATOPS uses every TIC entry in the field, including those the TIC itself marks as artefacts or duplicates: remove these
from astroquery.mast import Catalogs
disp = Catalogs.query_criteria(catalog="TIC", ID=[int(x) for x in T.stars.ID]); bad = {str(r["ID"]) for r in disp if str(r["disposition"]) in ("ARTIFACT", "DUPLICATE")}; ok = ~T.stars.ID.astype(str).isin(bad).to_numpy(); print("removed, flagged in the TIC:", sorted(bad)); T.stars = T.stars[ok].reset_index(drop=True); T.pix_coords = [x[ok] for x in T.pix_coords]
print("target pixel, first sector:", np.round(T.pix_coords[0][0], 2), "aperture centre:", aps[0].mean(0)); T.calc_depths(tdepth=q["depth"], all_ap_pixels=aps); print(T.stars[["ID", "Tmag", "sep (arcsec)", "fluxratio", "tdepth"]].query("tdepth > 0").to_string()); cc = f"data/external/exofop_{d['tic']}/soar_contrast.csv"; R = []
for k in range(nrun):
    t = time.time(); np.random.seed(seed + k); T.calc_probs(time=np.array(q["time"]), flux_0=np.array(q["flux"]), flux_err_0=q["err"], P_orb=q["P"], contrast_curve_file=cc if CC else None, filt="TESS", N=1000000, parallel=True, verbose=0, exptime=10/1440, nsamples=5); pr = T.probs.set_index("scenario").prob.groupby(level=0).sum(); R.append(dict(FPP=float(T.FPP), NFPP=float(T.NFPP), probs={a: float(b) for a, b in pr.items()})); print(f"run {k}: FPP {T.FPP:.4g} NFPP {T.NFPP:.4g} ({time.time()-t:.0f} s)", flush=True)
    if k == 0: print(T.probs[["ID", "scenario", "prob"]].sort_values("prob", ascending=False).head(10).to_string())
F, N = np.array([r["FPP"] for r in R]), np.array([r["NFPP"] for r in R]); print(f"TOI-{key} {sig}: FPP {F.mean():.4g} +- {F.std():.2g}; NFPP {N.mean():.4g} +- {N.std():.2g} ({nrun} runs of 1e6 draws; contrast curve {CC})"); json.dump(dict(runs=R, FPP=[F.mean(), F.std()], NFPP=[N.mean(), N.std()], contrast_curve=CC), open(f"results/fpp_{key}{sig}_{seed}{'' if CC else '_nocc'}.json", "w"), indent=1)
