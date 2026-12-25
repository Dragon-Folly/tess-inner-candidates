"""From the harvested Zenodo records: (1) TIC/TOI numbers named in titles and descriptions, (2) every csv/tsv/txt/dat/json table under 8 MB, scanned for a TIC-like and a period-like column."""
import json, re, html, io, time, pathlib, urllib.request, concurrent.futures as cf, numpy as np, pandas as pd
O = pathlib.Path("data/external/zenodo"); UA = {"User-Agent": "transit-search/1.0"}; R = json.loads((O/"records.json").read_text()); (O/"files").mkdir(exist_ok=True); toi = pd.read_csv("data/catalogs/exofop_toi.csv"); T2 = {str(int(float(t))): int(i) for t, i in zip(toi.TOI, toi["TIC ID"])}; text = []
for r in R:
    m = r["metadata"]; s = m["title"] + " \n " + html.unescape(re.sub(r"<[^>]+>", " ", m.get("description", ""))); who = m["creators"][0]["name"] if m.get("creators") else "?"; per = [float(x) for x in re.findall(r"(\d+\.\d{2,})[\s\-\u2010-\u2015]*d(?:ays?|\b)", s)]
    for t in set(re.findall(r"TIC[\s\-]*(\d{5,10})", s)) | {str(T2[x]) for x in set(re.findall(r"TOI[\s\-]*(\d{3,5})", s)) if x in T2}: text.append(dict(tic=int(t), periods=per[:12], date=m.get("publication_date"), who=who, title=m["title"][:120], rec=r["id"]))
X = pd.DataFrame(text); X.to_json(O/"text_mentions.json", orient="records"); print(len(X), "star mentions,", X.tic.nunique(), "stars,", len(R), "records"); jobs = [(r["id"], f["key"], f["size"], f["links"]["self"]) for r in R for f in r.get("files", []) if re.search(r"\.(csv|tsv|dat|txt|json|ecsv|parquet)$", f["key"], re.I) and 200 < f["size"] < 8e6 and not re.search(r"lightcurve|light_curve|_lc|flux|readme|license|requirements|manifest|sha256|environment", f["key"], re.I)]; print(len(jobs), "tables,", round(sum(j[2] for j in jobs)/1e6), "MB; zips:", sum(f["key"].endswith(".zip") for r in R for f in r.get("files", [])))
def dl(j):
    p = O/"files"/(str(j[0]) + "__" + re.sub(r"[^\w.\-]", "_", j[1]))
    if p.exists(): return p
    for k in range(4):
        try: p.write_bytes(urllib.request.urlopen(urllib.request.Request(j[3], headers=UA), timeout=60).read()); return p
        except Exception as e: time.sleep(4 + 6*k)
    return None
t0 = time.time()
with cf.ThreadPoolExecutor(5) as ex: P = list(ex.map(dl, sorted(jobs, key=lambda j: j[2])[:2100]))
print("downloaded", sum(p is not None for p in P), "in", round(time.time() - t0), "s")
