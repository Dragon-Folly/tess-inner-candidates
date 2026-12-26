# Two sub-Neptunes around TOI-4298

NASA's TESS satellite sees two repeating dips in the light of TOI-4298, a star 125 parsecs away. A faint star right next to it could have caused them. Brightness measurements by ESA's Gaia satellite now show that it did not, and that leaves two planets as the explanation.

**[Read the paper (PDF)](paper/paper.pdf)** · [Survey report (PDF)](paper/survey_report.pdf) · [Structured summary](REPORT.md) · [Predicted transits for 2027](results/next_transits.csv)

> **Status, 25 December 2026.** Draft, not peer reviewed. An AI model (Claude Opus 5.6) chose the methods, wrote the code and drafted the text. The author, Vir Karu, has not yet finished checking it, and no independent expert has. The planets are validated statistically; their masses have not been measured.

| | TOI-4298 b | TOI-4298 c |
|---|---|---|
| Orbital period | 9.99500 ± 0.00002 d | 28.896 d on average, drifting by hours |
| Radius | 2.17 ± 0.13 R⊕ | 2.83 ± 0.16 R⊕ |
| Transit depth | 249 ± 21 ppm | 422 ± 30 ppm |
| Eclipse the neighbour star would need | 7.3% | 12% |
| Eclipse measured by Gaia | −0.06 ± 0.14% | 0.34 ± 0.27% |
| False-positive probability | 0.002% | 0.0006% |

![Brightness of the neighbour star measured by Gaia during transits, against the eclipse that would be needed](figures/gaia_neighbours_toi4298.png)

## What is new, and what is not

**Not new: the signals.** TESS lists the outer one as TOI-4298.01. [kevinlizarazo/tess-hunt](https://github.com/kevinlizarazo/tess-hunt) and the ExoFOP user basayodelcastillo found its true period. [eumemic/exoplanets](https://github.com/eumemic/exoplanets) listed the inner one on 8 October 2026, and tess-hunt, [Daniel](https://zenodo.org/records/25210788) and [byrohan/wonder](https://github.com/byrohan/wonder) studied it before this work. The Gaia test itself was introduced by [Panahi et al. (2022)](https://doi.org/10.1051/0004-6361/202244207).

**New: the evidence that they are planets.** We found no earlier publication that uses Gaia's fourth data release (2 December 2026) to test the neighbour of TOI-4298. The paper adds that test for both signals, limits on unseen companion stars, and new parameters for the star, which is old and poor in metals.

## The search behind it

The signal of TOI-4298 b came out of a blind search of 5,857 stars. The [survey report](paper/survey_report.pdf) describes it, including a weaker planet candidate at 9.55 days around TOI-1892.

- Of the 439 known TESS candidates in the sample that should have an S/N above 15, the search recovered 369 (84%). Another 41 were detected but failed one of the quality cuts, and 29 were not detected ([list](results/known_recovery.csv)).
- 18,942 scrambled light curves predict 20 ± 3 false alarms among the 514 signals found. For signals as strong as TOI-4298 b (S/N above 10), they predict 0.5 ± 0.5.
- Every signal that passed the cuts but matched no public list automatically is in [this table](results/unlisted_diagnostics.csv), with our verdict on it.

## What is here

| Folder | Content |
|---|---|
| `paper/` | paper and survey report (PDF, Typst source, table values) |
| `figures/` | all figures as PDF and PNG |
| `results/` | detections, fits, test results, predicted transits |
| `data/` | the two light curves, star samples and Gaia neighbours |
| `src/transitsearch/` | cleaning, transit search, vetting, pixel modelling, Gaia epoch data |
| `scripts/` | numbered in the order they were written: 00–27 samples, downloads and searches; 28–37 and 43–48 tests; 38–42 tables and figures; 49–62 the Gaia tests, the star and planet c |

## Check it yourself

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt -e .
.venv/bin/python scripts/60_fetch_inputs.py gaia              # Gaia files from ESA, 10 to 30 minutes
.venv/bin/python scripts/59_host_motion.py                    # does the star itself wobble?
.venv/bin/python scripts/43_transit_times.py 4298             # transit times of planet c
.venv/bin/python scripts/30_joint_fit.py 4298 prior 6000      # joint transit fit, several minutes
```

Rebuild the figures and both papers from the stored results:

```bash
.venv/bin/python scripts/40_figures.py
.venv/bin/python scripts/53_gaia_figure.py 4298
.venv/bin/python scripts/42_paper_values.py
.venv/bin/python -c "import typst; [typst.compile(f'paper/{n}.typ', output=f'paper/{n}.pdf', root='.') for n in ('paper', 'survey_report')]"
```

[`scripts/run_targets.sh`](scripts/run_targets.sh) lists the exact command for every test. The pixel tests and the Gaia test of the neighbours also need the TESS pixel files, which `scripts/16_get_tpf.py` fetches (about 1 GB). The false-positive probabilities need [TRICERATOPS](https://github.com/stevengiacalone/triceratops) in a separate environment. The full survey downloads about 21,000 light curves from the public [TESS archive on AWS](https://registry.opendata.aws/collab/stsci/) and takes much longer.

## Cite and reuse

Please cite the paper: Karu, V. (2026), *Two sub-Neptunes around the metal-poor star TOI-4298, validated with Gaia DR4 photometry*, draft, this repository. GitHub's "Cite this repository" button gives the reference in other formats.

The code is under the [MIT licence](LICENSE). The papers, figures and result tables are under [CC BY 4.0](LICENSE-text-and-data.md): use them freely and give credit. Files taken from Gaia keep ESA's own terms.

Found a mistake? Please [open an issue](https://github.com/Dragon-Folly/tess-inner-candidates/issues). Corrections from people who know the data are very welcome.

## Data and credits

TESS data are from the Mikulski Archive for Space Telescopes (NASA), stellar parameters of TOI-1892 from the TESS Input Catalog. This work uses data from the ESA mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). The SOAR image (C. Ziegler) and the CHIRON spectrum (S. Quinn) are from ExoFOP. The papers list all references.
