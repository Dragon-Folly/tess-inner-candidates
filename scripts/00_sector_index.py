"""Build an index of TESS sectors in the public AWS mirror: sector -> (timestamp, cadence-id) used in SPOC 2-min file names.
Also download the per-sector 2-min target lists published by the TESS Science Office."""
import re, sys, json, concurrent.futures as cf, urllib.request, pathlib
OUT = pathlib.Path(sys.argv[1]); (OUT/"target_lists").mkdir(parents=True, exist_ok=True)
S3 = "https://stpubdata.s3.amazonaws.com/"
def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "transit-search/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r: return r.read()
def one(sec):
    out = {"sector": sec}
    try:
        txt = get(f"{S3}?list-type=2&max-keys=40&prefix=tess/public/tid/s{sec:04d}/").decode()
        m = re.findall(r"tess(\d+)-s(\d{4})-(\d{16})-(\d{4})-s_lc\.fits", txt)
        if m: out.update(stamp=m[0][0], cad=m[0][3])
    except Exception as e: out["err_s3"] = repr(e)[:80]
    for v in ("v1", "v2"):
        try:
            b = get(f"https://tess.mit.edu/wp-content/uploads/all_targets_S{sec:03d}_{v}.csv")
            (OUT/"target_lists"/f"S{sec:03d}.csv").write_bytes(b); out["targets"] = b.count(b"\n"); break
        except Exception as e: out["err_list"] = repr(e)[:60]
    return out
with cf.ThreadPoolExecutor(16) as ex: rows = list(ex.map(one, range(1, 121)))
(OUT/"sector_index.json").write_text(json.dumps(rows, indent=0))
have = [r["sector"] for r in rows if "stamp" in r]; lists = [r["sector"] for r in rows if "targets" in r]
print("sectors with SPOC 2-min files on AWS:", len(have), "max", max(have) if have else None, "missing", [s for s in range(1, max(have)+1) if s not in have])
print("sectors with target lists:", len(lists), "max", max(lists) if lists else None, "missing", [s for s in range(1, max(have)+1) if s not in lists])
print(rows[0], rows[-10] )
