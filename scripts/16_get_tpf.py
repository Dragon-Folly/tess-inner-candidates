"""Fetch SPOC target pixel files. usage: 16_get_tpf.py TIC sector [sector ...]"""
import sys, pathlib, concurrent.futures as cf
from transitsearch import io, pixel
idx = io.load_index("data/catalogs/sector_index.json"); C = pathlib.Path("data/tpf"); tic = int(sys.argv[1])
def g(s):
    t = pixel.load_tpf(tic, s, idx, C); return s, None if t is None else (t["flux"].shape, t["cam"], t["ccd"], t["col0"], t["row0"])
with cf.ThreadPoolExecutor(4) as ex:
    for r in ex.map(g, map(int, sys.argv[2:])): print(tic, *r, flush=True)
