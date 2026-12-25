"""Digitise the SOAR/HRCam 5-sigma sensitivity curves from the vector PDFs on ExoFOP (Ziegler et al.): marker centres mapped with the axis tick labels."""
import pymupdf, numpy as np, pathlib
for tic in (63698669, 146282666):
    p = pymupdf.open(f"data/external/exofop_{tic}/soar.pdf")[0]; W = [(w[4], (w[0] + w[2])/2, (w[1] + w[3])/2) for w in p.get_text("words")]
    xt = [(float(a), x) for a, x, y in W if a in ("0.0", "0.5", "1.0", "1.5", "2.0", "2.5", "3.0")]; yt = []
    x_left = min(x for _, x in xt); cand = [(float(a), y, x) for a, x, y in W if a in tuple("01234567")]
    left = min(c[2] for c in cand); yt = [(v, y) for v, y, x in cand if abs(x - left) < 3]
    ax = np.polyfit([x for _, x in xt], [v for v, _ in xt], 1); ay = np.polyfit([y for _, y in yt], [v for v, _ in yt], 1); print(tic, "x ticks", len(xt), "y ticks", len(yt), "residuals", np.abs(np.polyval(ax, [x for _, x in xt]) - [v for v, _ in xt]).max().round(4), np.abs(np.polyval(ay, [y for _, y in yt]) - [v for v, _ in yt]).max().round(4))
    m = sorted({((d["rect"].x0 + d["rect"].x1)/2, (d["rect"].y0 + d["rect"].y1)/2) for d in p.get_drawings() if len(d["items"]) == 8 and all(i[0] == "c" for i in d["items"]) and d["rect"].width < 8}); q = np.array([(np.polyval(ax, x), np.polyval(ay, y)) for x, y in m]); print(np.round(q, 3).tolist())
    q = q[q[:, 0] > 0.0]; np.savetxt(f"data/external/exofop_{tic}/soar_contrast.csv", q, delimiter=",", fmt="%.4f")
