"""Search DataCite (Zenodo, MAST, Figshare, OSF ... DOIs) for given strings. usage: novelty_datacite.py STR [STR...]"""
import sys, json, re, html, urllib.request, urllib.parse
for q in sys.argv[1:]:
    u = "https://api.datacite.org/dois?" + urllib.parse.urlencode({"query": f'"{q}"', "page[size]": 40, "sort": "-created"})
    try: j = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "transit-search/1.0"}), timeout=60).read())
    except Exception as e: print("###", q, "ERROR", repr(e)[:100]); continue
    print(f"### {q}: {j['meta']['total']} records")
    for d in j["data"]:
        a = d["attributes"]; ds = " ".join(x.get("description") or "" for x in a.get("descriptions", [])); ds = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", ds))); i = ds.find(q); print("  ", (a.get("created") or "")[:10], a["doi"], "|", a["publisher"] if isinstance(a["publisher"], str) else a["publisher"].get("name"), "|", "; ".join(c["name"] for c in a["creators"])[:60], "|", a["titles"][0]["title"][:150], "|", ("..." + ds[max(i-120, 0):i+200]) if i >= 0 else "")
