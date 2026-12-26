# Structured report

25 December 2026. Author: Vir Karu. Methods, code and text prepared with Claude Opus 5.6, an AI model. Draft, not peer reviewed. Full accounts: [paper on TOI-4298](paper/paper.pdf) and [survey report](paper/survey_report.pdf).

**Result.** A blind search of 5,857 TESS stars ended with two signals that we studied in detail. Brightness measurements from Gaia's fourth data release now remove the main doubt about the stronger one, TOI-4298 b, and about the known outer signal of the same star, TOI-4298 c. We regard both as statistically validated planets. The weaker signal, around TOI-1892, stays a candidate. **None of the signals is a new discovery**: others had listed all of them before (section 4).

## 1. Target summary

| | TOI-4298 | TOI-1892 |
|---|---|---|
| Star ID | HD 14989, TIC 146282666, Gaia DR4 4967249906845494144 | TIC 63698669, Gaia DR4 2315199685663097984 |
| Mission and data | TESS, 2-minute SPOC light curves (PDCSAP); Gaia DR4 epoch data | the same |
| Sectors | 3, 30, 104, 105, 106, 107 | 2, 29, 69, 96, 106, 107 |
| Position (ICRS) | 02:23:57.16 −34:06:35.8 | 00:20:39.68 −33:59:04.1 |
| Brightness and distance | V = 9.64, 124.7 pc | V = 10.70, 97 pc |
| Temperature, radius, mass | 6000 ± 136 K, 1.266 ± 0.056 R☉, 0.905 ± 0.057 M☉ (this work) | 5431 K, 0.795 R☉, 0.95 M☉ (TESS Input Catalog) |
| Metallicity [Fe/H] | −0.48 ± 0.10 | not used |
| Other known signals | none | TOI-1892.01 (one dip), TOI-1892.02 (29.35 d) |

## 2. Parameters

Medians and 68% ranges from joint fits of the signals of each star.

| | TOI-4298 b | TOI-4298 c (TOI-4298.01) | TOI-1892, 9.55 d |
|---|---|---|---|
| Orbital period (d) | 9.995002 +0.000023 −0.000020 | 28.896 (average) | 9.550588 +0.000031 −0.000035 |
| Epoch T0 (BJD, TDB) | 2458389.333 ± 0.005 | 2458398.406 ± 0.014 | 2458363.103 +0.008 −0.006 |
| Transit depth (ppm) | 249 ± 21 | 422 +30 −29 | 278 +29 −30 |
| Transit duration (h) | 5.06 +0.15 −0.14 | 7.15 +0.19 −0.17 | 3.44 +0.13 −0.14 |
| **Planet radius (R⊕)** | **2.17 ± 0.13** | **2.83 ± 0.16** | **1.44 ± 0.11** |
| S/N and SDE in the blind search | 11.8 and 14.6 | 8.6 and 8.4, at half the period | 8.1 and 11.2 |
| Transits observed | 13 | 6 | 15 |
| Equilibrium temperature (K) | 1098 | 771 | 794 |

Predicted transit times for 2027 are in [results/next_transits.csv](results/next_transits.csv). Planet c is not listed there, because its transits drift by hours.

## 3. Vetting verdict

| Diagnostic | TOI-4298 b | TOI-4298 c | TOI-1892, 9.55 d |
|---|---|---|---|
| Odd and even transits equally deep | **Pass** (1.1σ) | **Pass** (0.1σ) | **Pass** (0.9σ) |
| No secondary eclipse at phase 0.5 | **Pass** (1.3–1.6σ) | **Pass** (0.2–0.5σ) | **Pass, but the weakest result** (1.2–2.6σ) |
| Not a spacecraft rhythm (13.7-d orbit, momentum dumps) | **Pass** (0.730 orbits) | **Pass** (2.11 orbits; transits drift against the orbit) | **Pass** (0.697 orbits) |
| Duration fits the star's density | **Pass** (0.61 against 0.63 ± 0.09 g/cm³) | **Pass** (same fit) | **Pass** (1.56 against 2.66 ± 0.59 g/cm³, 1.6σ) |
| Same depth in all transits | **Pass** | **Pass** | **Pass** |
| Not noise (scrambled light curves) | **Pass** (0 of 1,000 as strong) | listed by TESS (S/N 10); seen in all six sectors | **Pass** (0 of 4,000) |
| Present in sectors not used to find it | **Pass** (7.4σ) | **Pass** (found in Sectors 3 and 30, seen in 104–107) | **Pass** (6.1σ) |
| Nearest suspect star, TESS pixels | open (1.8% of tests confuse the two) | open (1.0%) | **Pass** (0 of 400) |
| Nearest suspect star, Gaia brightness | **Pass** (9 measurements; needs 7.3%, upper limit 0.4%) | **Pass** (3 measurements; needs 12%, upper limit 1.2%) | **Pass** (2 measurements; odds lowered about 100 times) |
| Unseen companion stars | 4.4% of simulated companions remain | the same | no sign of one |
| False-positive probability (validation needs < 1.5%, and < 0.1% for nearby stars) | **Pass** (0.002%) | **Pass** (0.0006%) | formally passes (0.08%), but S/N 8 is too low for this method |

**Overall confidence**

- *TOI-4298 b and c:* high. The one realistic alternative, eclipses of the star 6″ away, is ruled out by direct measurement, partly at the very moments of the transits.
- *TOI-1892, 9.55 d:* moderate. In a survey of this size, one or two chance signals of that strength are expected.

**By-products.** The transits of TOI-4298 c deviate by hours from a constant period (first shown on ExoFOP on 2 December 2026, confirmed here). Two isolated dips of the same star, 2,120.4 days apart, are unexplained. They could come from a third planet, but both lie close to the start of a TESS sector, where instrumental trends are common.

## 4. Who saw these signals first

- *TOI-4298 c:* listed by TESS as TOI-4298.01 with a period of 722 d; the true period of 28.9 d was reported by [kevinlizarazo/tess-hunt](https://github.com/kevinlizarazo/tess-hunt) and by the ExoFOP user basayodelcastillo.
- *TOI-4298 b:* listed as a candidate by [eumemic/exoplanets](https://github.com/eumemic/exoplanets) (8 October 2026) and studied by [kevinlizarazo/tess-hunt](https://github.com/kevinlizarazo/tess-hunt), [Daniel](https://zenodo.org/records/25210788) and [byrohan/wonder](https://github.com/byrohan/wonder).
- *TOI-1892, 9.55 d:* a row in the raw detections of [eumemic/exoplanets](https://github.com/eumemic/exoplanets) (8 October 2026), and measured but not claimed by [theosteige/astra-exoplanets](https://github.com/theosteige/astra-exoplanets) (13 December 2026). The paper on the 29.35-d object ([Tarr et al. 2026](https://doi.org/10.3847/2515-5172/aecf6c)) does not mention it.

What this work adds is an independent detection, a complete and documented set of tests, and, for TOI-4298, the Gaia measurements that decide the case.

## 5. Decisions log

| Choice | Value | Why |
|---|---|---|
| Data source | SPOC 2-minute PDCSAP flux, public AWS copy of MAST | Best-calibrated TESS product, no login needed |
| Targets | 4,000 FGK dwarfs, 1,561 M dwarfs, 391 TOI hosts | All have data in Sectors 97–109, which public SPOC multi-sector searches had not used |
| Bad data | quality flag = 0 only | Strict, but costs few measurements |
| Outliers | clipped upwards only, 4σ | Removes flares and can never remove a transit |
| Binning | 10 min (6 min for M dwarfs) | Several points across the shortest expected transit, much less computing |
| Detrending | biweight, 0.75 d (0.4 d for M dwarfs) | At least three times the longest expected transit |
| Orbit ends | trimmed adaptively, 0.08–1.2 d | Ramps there caused most false alarms |
| Period grid | 0.5–25 d (0.25–16 d for M dwarfs), Ofir (2014) spacing | Keeps at least three transits in most light curves and loses none between grid points |
| Box lengths | 0.4–1.05 × the duration expected from the star's density | Avoids unphysical durations |
| Thresholds | S/N > 7, SDE > 7.5 (8 for M dwarfs), plus shape cuts | Set with scrambled data: at these limits 20 ± 3 false alarms are expected among the 514 signals found |
| Fit | both signals together, a free baseline for each transit | Carries the detrending uncertainty into the errors |
| Star TOI-4298 | new fit with measured metallicity | The catalogue values assume the metallicity of the Sun |
| Gaia brightness | median of the 7 to 9 chips per pass; first month left out | Robust against single bad chips; the first month is less well calibrated |
| Bad Gaia readings | their rate is measured on the same star and included | A single low reading must not decide the result |
| Focus of the paper | TOI-4298 only | One star, one clear claim; TOI-1892 cannot be settled with present data |

## 6. Errors found and corrected on the way

- The first false-positive run returned a probability of exactly 1, because the flux was centred on 0 and not on 1.
- That calculation also counted a catalogue artefact (TIC 63698671) as a neighbour of TOI-1892; removing it changed the probability from 0.028 to 0.024.
- Stars in two samples were counted twice (5,952 instead of 5,857).
- The search limit for M dwarfs was first quoted as SDE 7.5; it was 8.
- A first, smaller scramble test showed no false alarms above S/N 7.5 and SDE 8; the larger one (18,942 light curves) shows that about 8 are expected.
- The timing anomaly of TOI-4298 c was first blamed on the Sector 30 transit alone; Sector 3 could equally be the odd one.
- The first public version of the paper gave the recovery rates before the quality cuts (410 of 439 known candidates instead of 369) and counted false alarms from one search pass per scrambled light curve (19 expected instead of 20).
- Earlier versions used the catalogue values for the star TOI-4298. With the new ones the radius of planet b is 2.17 instead of 2.10 R⊕.

## 7. What would strengthen the result

- *TOI-4298:* a check of the analysis by experts, then transit times of planet c from space (CHEOPS can observe the star from late August to late November 2027) and a mass from radial velocities.
- *TOI-1892:* more transits from space; CHEOPS can observe the star from late July to early November 2027.
