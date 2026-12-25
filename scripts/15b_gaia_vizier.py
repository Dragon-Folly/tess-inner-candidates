"""Gaia DR3 cone from VizieR (I/355/gaiadr3), written with the same column names as 15_gaia.py. usage: 15b_gaia_vizier.py TIC ra dec radius_arcsec"""
import sys, io, pathlib, urllib.request, urllib.parse, pandas as pd
tic, ra, de, r = sys.argv[1], *map(float, sys.argv[2:5]); fn = pathlib.Path(f"data/gaia/tic{tic}.csv")
M = {"Source": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "Plx": "parallax", "e_Plx": "parallax_error", "pmRA": "pmra", "pmDE": "pmdec", "RUWE": "ruwe", "Gmag": "phot_g_mean_mag", "BPmag": "phot_bp_mean_mag", "RPmag": "phot_rp_mean_mag", "RV": "radial_velocity", "e_RV": "radial_velocity_error", "NSS": "non_single_star", "IPDfmp": "ipd_frac_multi_peak", "Teff": "teff_gspphot"}
for host in ("vizier.cds.unistra.fr", "vizier.cfa.harvard.edu", "vizier.nao.ac.jp"):
    try:
        u = f"https://{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": "I/355/gaiadr3", "-c": f"{ra:.9f} {de:+.9f}", "-c.rs": r, "-out.max": 500, "-out": ",".join(M)})
        b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "transit-search/1.0"}), timeout=40).read().decode("utf8", "replace")
        L = [l for l in b.split("\n") if l.strip() and not l.startswith("#")]; d = pd.read_csv(io.StringIO("\n".join([L[0]] + L[3:])), sep="\t"); d = d.rename(columns={k: v for k, v in M.items()}); d = d.apply(lambda c: pd.to_numeric(c, errors="coerce") if c.name != "source_id" else c); assert "ra" in d and len(d); d.to_csv(fn, index=False); print(host, "saved", fn, len(d)); break
    except Exception as e: print(host, repr(e)[:150])
