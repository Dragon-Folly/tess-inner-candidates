"""Harvest recent Zenodo records about TESS transit candidates: metadata, TIC numbers in the text, and small tables with TIC + period columns."""
import json, re, html, io, time, pathlib, urllib.request, urllib.parse, concurrent.futures as cf, pandas as pd
O = pathlib.Path("data/external/zenodo"); UA = {"User-Agent": "transit-search/1.0"}; recs = {}
def get(u, t=60): return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=t).read()
Q = ['TESS AND "planet candidate"', 'TESS AND "planet candidates"', 'TESS AND "transit signal"', 'TESS AND TIC AND transit', 'TESS AND TOI AND candidate', '"transiting planet candidate"', 'TESS AND "sub-Neptune"', 'TESS AND "super-Earth"', 'exoplanet AND "blind search" AND TESS', 'TESS AND "pre-registered"', 'TESS AND "transit search"']
def page(a):
    q, p = a
    for k in range(4):
        try: return json.loads(get("https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": f"({q}) AND publication_date:[2026-03-01 TO 2026-12-31]", "size": 25, "page": p, "sort": "mostrecent"})))["hits"]
        except Exception as e: time.sleep(3 + 3*k); err = e
    print("failed", q, p, repr(err)[:80]); return dict(hits=[], total=0)
with cf.ThreadPoolExecutor(3) as ex:
    first = list(ex.map(page, [(q, 1) for q in Q])); more = [(q, p) for q, h in zip(Q, first) for p in range(2, min(9, (h["total"] - 1)//25 + 2))]; print("totals:", {q: h["total"] for q, h in zip(Q, first)}, "extra pages", len(more), flush=True)
    for h in first + list(ex.map(page, more)):
        for r in h["hits"]: recs[r["id"]] = r
print(len(recs), "distinct records"); (O/"records.json").write_text(json.dumps(list(recs.values())))
