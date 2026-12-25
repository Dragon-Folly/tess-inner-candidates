# Final report: the strongest planet candidates

25 December 2026. Search, analysis and text by Claude Opus 5.6 (an AI model), run autonomously. Not peer reviewed. The full account is in [paper/paper.pdf](paper/paper.pdf).

**Result.** A blind search of 5,857 TESS stars ends with two planet candidates that survive a full set of tests. Both orbit stars that already had a known candidate near 29 days. **Neither signal is a new discovery**: other public projects had listed both periods before (section 4). Neither meets the usual limits for calling it a validated planet.

## 1. Target summary

| | TOI-1892 | TOI-4298 |
|---|---|---|
| Star ID | TIC 63698669, Gaia DR3 2315199685663097984 | TIC 146282666, Gaia DR3 4967249906845494144 |
| Mission and data | TESS, 2-minute SPOC light curves (PDCSAP) | TESS, 2-minute SPOC light curves (PDCSAP) |
| Sectors | 2, 29, 69, 96, 106, 107 | 3, 30, 104, 105, 106, 107 |
| Position (ICRS) | 00:20:39.68 −33:59:04.1 | 02:23:57.16 −34:06:35.8 |
| Brightness and distance | T = 9.93, 97.4 pc | T = 9.13, 125.1 pc |
| Temperature, radius, mass | 5431 K, 0.795 R☉, 0.95 M☉ | 6090 K, 1.221 R☉, 1.14 M☉ |
| Known candidates | TOI-1892.01 (one dip), TOI-1892.02 (29.35 d) | TOI-4298.01 (28.9 d) |

## 2. Candidate parameters

Medians and 68% ranges from a joint fit with the known outer candidate.

| | TOI-1892, inner signal | TOI-4298, inner signal |
|---|---|---|
| Orbital period (d) | 9.550588 +0.000031 −0.000035 | 9.995005 +0.000023 −0.000022 |
| Epoch T0 (BJD, TDB) | 2458363.1032 +0.0084 −0.0057 | 2458389.3317 +0.0049 −0.0046 |
| Transit depth (ppm) | 278 +29 −30 | 250 ± 21 |
| Transit duration (h) | 3.44 +0.13 −0.14 | 4.99 +0.15 −0.13 |
| **Planet radius (R⊕)** | **1.44 ± 0.11** | **2.10 ± 0.13** |
| S/N in the blind search (red noise included) | 8.1; 8.3 with the known signals masked | 11.8 |
| SDE in the blind search | 11.2; 12.1 with the known signals masked | 14.6 |
| Transits observed | 15 | 13 |
| Equilibrium temperature (K) | 794 | 1054 |

Predicted transit times for 2027 are in [results/next_transits.csv](results/next_transits.csv).

## 3. Vetting verdict

| Diagnostic | TOI-1892, 9.55 d | TOI-4298, 9.995 d |
|---|---|---|
| Odd and even transits equally deep | **Pass** (0.9σ) | **Pass** (1.2σ) |
| No secondary eclipse at phase 0.5 | **Pass, but the weakest result** (1.2–2.6σ, depending on the baseline) | **Pass** (1.3–1.6σ) |
| Not a spacecraft rhythm (13.7-d orbit, momentum dumps) | **Pass** (0.697 orbits; dumps ≥ 0.44 d away) | **Pass** (0.730 orbits; dumps ≥ 0.27 d away) |
| Duration fits the star's density | **Pass** (1.56 against 2.66 ± 0.59 g/cm³, 1.6σ) | **Pass** (0.61 against 0.88 ± 0.20 g/cm³) |
| Same depth in every sector | **Pass** | **Pass** |
| Transits near data gaps no deeper than the rest | **Pass** | **Pass** |
| Not noise (scrambled light curves) | **Pass** (0 of 4,000 as strong) | **Pass** (0 of 1,000) |
| Present in sectors not used to find it | **Pass** (6.1σ) | **Pass** (7.4σ) |
| Dip located on the target star | **Pass** (nearest suspect 18.8″ away, matches 0 of 400 tests) | **Open** (star 6″ away, disfavoured but not excluded) |
| False-positive probability (validation needs < 0.015, and < 0.001 for nearby stars) | **Open** (0.024; 0.008 nearby) | **Open** (0.005; 0.0011 nearby) |

**Overall confidence**

- *TOI-4298, 9.995 d:* high that the dips are real and periodic; the open question is whether they belong to the target or to the faint star 6″ away.
- *TOI-1892, 9.55 d:* moderate. It passes every false-alarm test, but its S/N of 8–9 is at the edge of what the data can show. In a survey of this size, one or two chance signals of that strength are expected. The simulated ones lined up just three deep dips or contained real transits of other planets, while this signal has 15 shallow transits. The phase-0.5 result should be checked again with new data.

**By-product.** The outer candidate TOI-4298.01 does not keep a constant period (χ² = 80 for 4 degrees of freedom). This was first shown on ExoFOP on 2 December 2026 and is confirmed here.

## 4. Who saw these signals first

- *TOI-1892, 9.55 d:* a row in the raw detections of [eumemic/exoplanets](https://github.com/eumemic/exoplanets) (8 October 2026), and measured but not claimed by [theosteige/astra-exoplanets](https://github.com/theosteige/astra-exoplanets) (13 December 2026). The paper on the 29.35-d object ([Tarr et al. 2026](https://doi.org/10.3847/2515-5172/aecf6c)) does not mention it.
- *TOI-4298, 9.995 d:* listed as a candidate by [eumemic/exoplanets](https://github.com/eumemic/exoplanets) (8 October 2026) and studied by [kevinlizarazo/tess-hunt](https://github.com/kevinlizarazo/tess-hunt), [Daniel](https://zenodo.org/records/25210788) and [byrohan/wonder](https://github.com/byrohan/wonder).

What this work adds is an independent detection of both and one complete, documented set of tests for each.

## 5. Autonomous decisions log

| Choice | Value | Why |
|---|---|---|
| Data source | SPOC 2-minute PDCSAP flux, public AWS copy of MAST | No local files were supplied; best-calibrated TESS product, no login needed |
| Targets | 4,000 FGK dwarfs, 1,561 M dwarfs, 391 TOI hosts | All have data in Sectors 97–109, which public SPOC multi-sector searches had not used; the paper lists the exact limits of each sample |
| Bad data | quality flag = 0 only | Strict, but costs few measurements |
| Outliers | clipped upwards only, 4σ | Removes flares and can never remove a transit |
| Binning | 10 min (6 min for M dwarfs) | Several points across the shortest expected transit, much less computing |
| Detrending | biweight, 0.75 d (0.4 d for M dwarfs) | At least three times the longest expected transit |
| Orbit ends | trimmed adaptively, 0.08–1.2 d | Ramps there caused most false alarms |
| Period grid | 0.5–25 d (0.25–16 d for M dwarfs), Ofir (2014) spacing | Keeps at least three transits in most light curves and loses none between grid points |
| Box lengths | 0.4–1.05 × the duration expected from the star's density | Avoids unphysical durations |
| Thresholds | S/N > 7, SDE > 7.5 (8 for M dwarfs), plus shape cuts | Set with scrambled data: at these limits 20 ± 3 false alarms are expected among the 514 signals found |
| Fit | both signals together, a free baseline for each transit | Carries the detrending uncertainty into the errors |
| Wording | "candidate", not "planet" | The limits for validation are not met |

## 6. Errors found and corrected on the way

- The first false-positive run returned a probability of exactly 1, because the flux was centred on 0 and not on 1.
- That calculation also counted a catalogue artefact (TIC 63698671) as a neighbour of TOI-1892; removing it changed the probability from 0.028 to 0.024.
- Stars in two samples were counted twice (5,952 instead of 5,857).
- The search limit for M dwarfs was first quoted as SDE 7.5; it was 8.
- A first, smaller scramble test showed no false alarms above S/N 7.5 and SDE 8; the larger one (18,942 light curves) shows that about 8 are expected.
- The timing anomaly of TOI-4298.01 was first blamed on the Sector 30 transit alone; Sector 3 could equally be the odd one.
- The first public version of the paper and README (same date) gave the recovery rates before the quality cuts. After the cuts, the survey recovers 369 of 439 known candidates with an expected S/N above 15, not 410. It also left out some limits of the samples and of the M-dwarf search, and counted false alarms from one search pass per scrambled light curve (19 expected instead of 20).

## 7. What would settle it

- *TOI-4298:* one night on a 1-metre telescope, to see whether the star 6″ away shows a 9% eclipse at a predicted time.
- *TOI-1892:* the same test on the star 18.8″ away (5.5%), then precise photometry from space, for example with CHEOPS.
