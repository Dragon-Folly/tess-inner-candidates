"""Verify the bibliography against Crossref (title, first author, journal, volume, page, year)."""
import json, urllib.request, concurrent.futures as cf
D = """10.1117/1.JATIS.1.1.014003 10.1117/12.2233418 10.1051/0004-6361:20020802 10.1051/0004-6361/201220860 10.3847/1538-3881/ab3984 10.1086/683602 10.1086/670067 10.3847/1538-3881/ab3467 10.1051/0004-6361/202243940 10.3847/1538-4365/abefe1 10.3847/1538-3881/abc6af 10.1093/mnras/staa3739 10.3847/2515-5172/aecf6c 10.3847/1538-3881/ab55e9 10.3847/1538-4365/aab4f9 10.1111/j.1365-2966.2006.11012.x 10.1088/0004-637X/750/2/112 10.1051/0004-6361/201629705 10.3847/1538-3881/aa80eb 10.3847/1538-4357/834/1/17 10.1088/1538-3873/aab694 10.3847/1538-4357/ac7c74 10.1086/345520 10.3847/1538-3881/153/2/77""".split()
def g(d):
    try:
        m = json.loads(urllib.request.urlopen(urllib.request.Request(f"https://api.crossref.org/works/{d}", headers={"User-Agent": "transit-search/1.0"}), timeout=40).read())["message"]; return d, m["title"][0][:110], m["author"][0].get("family") or m["author"][0].get("name"), len(m["author"]), (m.get("short-container-title") or m.get("container-title") or [""])[0], m.get("volume"), m.get("issue"), m.get("page") or m.get("article-number"), m["issued"]["date-parts"][0][0]
    except Exception as e: return d, "ERROR", repr(e)[:80]
import time
DONE = "10.1117/12.2233418 10.1051/0004-6361:20020802 10.1086/683602 10.1051/0004-6361/202243940 10.3847/1538-4365/abefe1 10.1093/mnras/staa3739 10.3847/1538-3881/ab55e9 10.1111/j.1365-2966.2006.11012.x 10.1088/1538-3873/aab694 10.3847/1538-4357/ac7c74".split()
D = [d for d in D if d not in DONE]
def slow(d): time.sleep(2.5); return g(d)
with cf.ThreadPoolExecutor(1) as p:
    for r in p.map(slow, D): print(*r, sep=" | ")
