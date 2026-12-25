"""Literature / repository search for prior claims about given targets (Zenodo + arXiv)."""
import sys, json, re, html, urllib.request, urllib.parse, concurrent.futures as cf
UA = {"User-Agent": "transit-search/1.0"}
def get(u): return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=60).read().decode("utf8", "replace")
def zen(q):
    try: j = json.loads(get("https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": f'"{q}"', "size": 12, "sort": "mostrecent"})))
    except Exception as e: return [f"zenodo error {e!r}"[:100]]
    return [f"[{h['metadata'].get('publication_date')}] {h['metadata'].get('title')} — {', '.join(c['name'] for c in h['metadata'].get('creators', []))[:60]} {h['links'].get('self_html') or h['links'].get('html', '')}" for h in j["hits"]["hits"]] or ["none"]
def arx(q):
    try: x = get("https://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": f'all:"{q}"', "max_results": 5}))
    except Exception as e: return [f"arxiv error {e!r}"[:100]]
    return [re.sub(r"\s+", " ", t) for t in re.findall(r"<entry>.*?<title>(.*?)</title>", x, re.S)] or ["none"]
def both(q): return q, zen(q), arx(q)
with cf.ThreadPoolExecutor(3) as ex:
    for q, z, a in ex.map(both, sys.argv[1:]):
        print(f"\n### {q}\n  Zenodo:"); [print("   ", t[:330]) for t in z]; print("  arXiv:"); [print("   ", t[:200]) for t in a]
