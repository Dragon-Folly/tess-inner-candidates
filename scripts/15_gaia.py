"""Gaia DR3 sources around a target, from whichever TAP service answers. usage: 15_gaia.py TIC ra dec radius_arcsec"""
import sys, io, json, urllib.request, urllib.parse, pathlib, concurrent.futures as cf, pandas as pd
tic, ra, de, r = sys.argv[1], *map(float, sys.argv[2:5]); fn = pathlib.Path(f"data/gaia/tic{tic}.csv"); cols = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,radial_velocity,radial_velocity_error,non_single_star,ipd_frac_multi_peak,phot_variable_flag,teff_gspphot"
def adql(tab, c=cols): return f"SELECT {c} FROM {tab} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{r/3600}))"
SV = {"ESA": ("https://gea.esac.esa.int/tap-server/tap/sync", adql("gaiadr3.gaia_source")), "ARI": ("https://gaia.ari.uni-heidelberg.de/tap/sync", adql("gaiadr3.gaia_source")), "NOIRLab": ("https://datalab.noirlab.edu/tap/sync", adql("gaia_dr3.gaia_source")), "AIP": ("https://gaia.aip.de/tap/sync", adql("gaiadr3.gaia_source"))}
def q(n):
    u, s = SV[n]
    try:
        b = urllib.request.urlopen(urllib.request.Request(u, data=urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s)).encode(), headers={"User-Agent": "transit-search/1.0"}), timeout=45).read().decode("utf8", "replace"); d = pd.read_csv(io.StringIO(b)); assert "ra" in d and len(d); return n, d
    except Exception as e: return n, repr(e)[:160]
with cf.ThreadPoolExecutor(4) as ex:
    for f in cf.as_completed([ex.submit(q, n) for n in SV]):
        n, d = f.result(); print(n, "->", len(d) if isinstance(d, pd.DataFrame) else d)
        if isinstance(d, pd.DataFrame) and not fn.exists(): d.to_csv(fn, index=False); print("saved", fn)
