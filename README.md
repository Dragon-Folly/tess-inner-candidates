# Two inner planet candidates around TOI-1892 and TOI-4298

A blind search of 5,857 stars observed by NASA's TESS satellite, and a close look at the two best signals it ended with.

**[Read the paper (PDF)](paper/paper.pdf)** · [Structured report](REPORT.md) · [Predicted transit times for 2027](results/next_transits.csv)

> **Status.** Candidates, not confirmed planets. Not peer reviewed. The search, the code and the text were produced autonomously by Claude Opus 5.6, an AI model, and no person has checked them independently.

| | TOI-1892 | TOI-4298 |
|---|---|---|
| Period | 9.55059 ± 0.00003 d | 9.99501 ± 0.00002 d |
| Transit depth | 278 ± 30 ppm | 250 ± 21 ppm |
| Radius, if a planet | 1.44 ± 0.11 R⊕ | 2.10 ± 0.13 R⊕ |
| S/N in the blind search | 8.1 | 11.8 |
| False-positive probability | 2.4% | 0.5% |
| Main open question | weak signal; faint dip at phase 0.5 | faint star 6″ away not excluded |

![Transits of TOI-1892 folded on the 9.55-day period (left) and on TOI-1892.02 (right)](figures/folded_toi1892.png)

## Neither signal is a new discovery

Both periods were public before this work. [eumemic/exoplanets](https://github.com/eumemic/exoplanets) listed both on 8 October 2026, the first in a table of raw detections and the second as a candidate. [theosteige/astra-exoplanets](https://github.com/theosteige/astra-exoplanets) measured the TOI-1892 signal on 13 December 2026, and [kevinlizarazo/tess-hunt](https://github.com/kevinlizarazo/tess-hunt), [Daniel](https://zenodo.org/records/25210788) and [byrohan/wonder](https://github.com/byrohan/wonder) looked at the one of TOI-4298. This repository adds an independent detection and one complete set of tests for each. The other credible signals in the survey were also known; the paper credits them in Appendix C.

## How reliable is the search?

- Of the 439 known TESS candidates in the sample that should have an S/N above 15, it recovered 369 (84%). Another 41 were detected but failed one of the quality cuts, and 29 were not detected ([list](results/known_recovery.csv)).
- 18,942 scrambled light curves predict 20 ± 3 false alarms among the 514 signals found. At the strength of the TOI-1892 signal, one or two are expected in the whole survey.
- Every signal that passed the cuts but matched no public list automatically is in [this table](results/unlisted_diagnostics.csv), with our verdict on it.

## What is here

| Folder | Content |
|---|---|
| `paper/` | the paper (PDF, Typst source, table values) |
| `figures/` | all figures as PDF and PNG |
| `results/` | detections, fits, test results, predicted transits |
| `data/` | the two light curves, star samples and Gaia neighbours |
| `src/transitsearch/` | cleaning, transit search, vetting, pixel modelling |
| `scripts/` | numbered in the order they were written: 00–27 samples, downloads, searches and lists of earlier claims; 28–37 and 43–48 tests; 38–42 tables, figures and predictions |

## Rebuild the figures and the paper

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt -e .
.venv/bin/python scripts/40_figures.py
.venv/bin/python scripts/42_paper_values.py
.venv/bin/python -c "import typst; typst.compile('paper/paper.typ', output='paper/paper.pdf', root='.')"
```

Repeat the main measurements from the included light curves:

```bash
.venv/bin/python scripts/test_bls.py                         # search code against Astropy
.venv/bin/python scripts/30_joint_fit.py 1892 prior 6000     # joint transit fit, a few minutes
.venv/bin/python scripts/43_transit_times.py 4298            # transit times of TOI-4298.01
.venv/bin/python scripts/46_edges.py 1892                    # do transits near data gaps carry the signal?
```

[`scripts/run_targets.sh`](scripts/run_targets.sh) lists the exact command for every test of the two stars.

The full survey downloads about 21,000 light curves from the public [TESS archive on AWS](https://registry.opendata.aws/collab/stsci/) and takes much longer. The pixel tests also need the target pixel files, which `scripts/16_get_tpf.py` fetches. The false-positive probabilities need [TRICERATOPS](https://github.com/stevengiacalone/triceratops) in a separate environment, because it requires older versions of NumPy.

## Data and credits

TESS data are from the Mikulski Archive for Space Telescopes (NASA). Stellar parameters are from the TESS Input Catalog, astrometry from ESA's Gaia DR3, and speckle limits and TOI information from ExoFOP. The paper lists all references and the other projects whose public results were used for comparison.

No licence has been chosen for this repository yet.
