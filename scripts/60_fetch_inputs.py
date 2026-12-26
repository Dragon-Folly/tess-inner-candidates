"""Download the public inputs of scripts 49 to 61 that are not stored in this repository.
Gaia DR4 epoch data come from the ESA archive and stay under its own licence (CC BY-NC 3.0 IGO); about 4 MB, up to 30 s per file. The MIST isochrones (options "mist") are one archive of 160 MB (four files of 80 MB each are kept).
SOAR speckle curves (option "soar") come from ExoFOP (C. Ziegler) and are needed by 31, 50 and 51.
usage: 60_fetch_inputs.py [gaia] [mist] [soar]"""
import io, pathlib, sys, tarfile, time, pandas as pd, requests
what = sys.argv[1:] or ["gaia"]; D = pathlib.Path("data/gaia_dr4"); D.mkdir(parents=True, exist_ok=True)
HOSTS = ["4967249906845494144", "2315199685663097984"]                # TOI-4298, TOI-1892
CHECK = ["5052878910345369600", "6780786172405987328", "5571486728048115200", "6036397799477687168", "5448626645927202304"]      # stars with a listed acceleration (59)
GHOST = ["4967249906846970880"]
CONTROL = {"49615683": "4965425679615517056", "142929481": "5054137026523976832", "401889117": "4849367245142049024", "165184228": "5046791567295915008", "9380768": "3187988785977092352", "143350469": "2971766457120866176", "281498280": "4920056565677305600", "117549840": "2420740604223270912"}      # eclipsing binaries (54): TIC number and Gaia DR4 source
def link(sid, product, out):
    if out.exists(): return print("have", out)
    for k in range(4):
        r = requests.get("https://gea.esac.esa.int/data-server/data", params=dict(ID=f"Gaia DR4 {sid}", RELEASE="Gaia DR4", RETRIEVAL_TYPE=product, DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv"), timeout=120)
        if r.ok and r.content[:200].count(b",") > 3: out.write_bytes(r.content); return print("saved", out, len(r.content))
        time.sleep(5*(k + 1))
    raise SystemExit(f"Gaia DR4 {sid} {product}: HTTP {r.status_code}")
if "gaia" in what:
    N = pd.concat([pd.read_csv(f"results/gaia_neighbours_{k}.csv", dtype={"source_id": str}) for k in ("4298", "4298c", "1892")]).source_id.unique()
    for s in N: link(s, "EPOCH_PHOTOMETRY_CCD", D/f"epoch_photometry_ccd_{s}.csv")
    for s in HOSTS + CHECK + GHOST: link(s, "EPOCH_ASTROMETRY", D/f"epoch_astrometry_{s}.csv")
    for s in HOSTS: link(s, "EPOCH_PARAMETERS_RVS_SINGLE", D/f"epoch_rv_{s}.csv")
    for t, s in CONTROL.items(): link(s, "EPOCH_PHOTOMETRY_CCD", D/f"control_tic{t}.csv")
if "mist" in what:
    M = pathlib.Path("data/mist"); M.mkdir(parents=True, exist_ok=True); W = [f"MIST_v1.2_feh_{f}_afe_p0.0_vvcrit0.4_UBVRIplus.iso.cmd" for f in ("p0.00", "m0.25", "m0.50", "m0.75")]
    if not all((M/w).exists() for w in W):
        r = requests.get("https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.4_UBVRIplus.txz", timeout=1800); r.raise_for_status()
        with tarfile.open(fileobj=io.BytesIO(r.content)) as t:
            for m in t:
                n = pathlib.PurePosixPath(m.name).name
                if m.isfile() and n in W: (M/n).write_bytes(t.extractfile(m).read()); print("saved", M/n)
if "soar" in what:
    E = "https://exofop.ipac.caltech.edu/tess/"
    for tic in (146282666, 63698669):
        out = pathlib.Path(f"data/external/exofop_{tic}/soar.pdf"); out.parent.mkdir(parents=True, exist_ok=True)
        if out.exists(): print("have", out); continue
        F = [x for x in requests.get(E + f"target.php?id={tic}&json", timeout=60).json()["files"] if x["fuser"] == "ziegler" and x["fname"].endswith(".pdf")]; r = requests.get(E + f"get_file.php?id={F[0]['fid']}", timeout=60); r.raise_for_status(); assert r.content[:4] == b"%PDF"; out.write_bytes(r.content); print("saved", out, F[0]["fname"])
