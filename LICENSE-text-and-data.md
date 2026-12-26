# Licence for the papers, figures and result tables

Copyright (c) 2026 Vir Karu

The papers (`paper/`), the figures (`figures/`), the reports (`README.md`, `REPORT.md`) and the result tables (`results/`) are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). You may copy, share and adapt them for any purpose, as long as you give credit, link to the licence and say if you changed something.

Please give credit like this:

> Karu, V. (2026). Two sub-Neptunes around the metal-poor star TOI-4298, validated with Gaia DR4 photometry. https://github.com/Dragon-Folly/tess-inner-candidates (CC BY 4.0)

The code (`src/`, `scripts/`) has its own licence: MIT, see [LICENSE](LICENSE).

## Data from others

The licences above cover only this work. They do not change the terms of the data it builds on:

| Files | Source | Terms |
|---|---|---|
| `data/gaia/`, `results/gaia_neighbours_*`, `results/gaia_control.csv`, `results/host_motion.json` | ESA mission Gaia, processed by DPAC | [CC BY-NC 3.0 IGO](https://www.cosmos.esa.int/web/gaia-users/license); credit ESA/Gaia/DPAC, no commercial use without ESA's permission |
| `data/lc_short/`, star samples in `data/catalogs/` | NASA mission TESS and the TESS Input Catalog, from MAST | public; follow the [MAST citation rules](https://archive.stsci.edu/publishing/mission-acknowledgements) |
| stellar and imaging information quoted in the papers | ExoFOP | public; cite [doi:10.26134/ExoFOP5](https://doi.org/10.26134/ExoFOP5) and the observers |

The Gaia epoch data and the MIST stellar models are not stored here. `scripts/60_fetch_inputs.py` downloads them from their owners.
