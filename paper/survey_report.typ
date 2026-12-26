// A blind transit search of 5,857 TESS stars, with a planet candidate at 9.55 days around TOI-1892
// Compile from the repository root: typst compile --root . paper/survey_report.typ paper/survey_report.pdf
#import "refs.typ": refs
#let used = ("astropy", "chen", "claret", "eisner", "emcee", "fulton", "gaiadr4", "giacalone", "hippke", "jenkins", "kovacs", "kreidberg", "ofir", "panahi", "pont", "ricker", "stassun", "tarr", "thompson", "ziegler")
#let V = json("values.json")
#let m(s) = eval(s, mode: "markup")
#let Re = $R_"⊕"$
#let doi(k) = "https://doi.org/" + refs.at(k).at(3)
#let ct(k) = link(doi(k))[#refs.at(k).at(0) (#refs.at(k).at(1))]          // Author et al. (year)
#let cp(..ks) = [(#ks.pos().map(k => link(doi(k))[#refs.at(k).at(0) #refs.at(k).at(1)]).join("; "))]    // (Author et al. year)
#let gh(r) = link("https://github.com/" + r)[#r]
#let zen(n) = link("https://zenodo.org/records/" + str(n))[Zenodo #n]
#let tl = table.hline(stroke: 0.8pt)
#let ml = table.hline(stroke: 0.4pt)

#set document(title: "A blind transit search of 5,857 TESS stars, with a planet candidate at 9.55 days around TOI-1892", author: "Vir Karu", date: datetime(year: 2026, month: 12, day: 25))
#set page(paper: "a4", margin: (x: 1.6cm, top: 1.8cm, bottom: 1.9cm), columns: 2, footer: context [#set text(7.5pt, fill: rgb("#666666")); Survey report, not peer reviewed. Prepared with an AI model; see the statement at the end. #h(1fr) #counter(page).display()])
#set columns(gutter: 0.65cm)
#set text(font: "Libertinus Serif", size: 9.6pt, lang: "en")
#set par(justify: true, leading: 0.56em, spacing: 0.72em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => block(above: 1.25em, below: 0.65em, text(11.5pt, weight: "bold", it))
#show heading.where(level: 2): it => block(above: 1.0em, below: 0.5em, text(9.9pt, weight: "bold", it))
#show figure.caption: it => align(left, text(8.4pt, it))
#show figure.where(kind: table): set figure.caption(position: top)
#show figure.where(kind: table): set block(breakable: false, above: 1.1em, below: 1.2em)
#show link: set text(fill: rgb("#174a8c"))
#set table(stroke: none, inset: (x: 4pt, y: 2.6pt))
#show table: set par(justify: false)
#show table: set text(hyphenate: false)

#place(top, scope: "parent", float: true, clearance: 1.9em)[
  #align(center)[
    #text(16.5pt, weight: "bold")[A blind transit search of 5,857 TESS stars, with a planet candidate at 9.55 days around TOI-1892]
    #v(0.25em)
    #text(11pt)[Vir Karu]
    #v(-0.15em)
    #text(8.8pt, fill: rgb("#444444"))[Survey report, 25 December 2026 #h(0.6em)·#h(0.6em) code, data and contact: #link("https://github.com/Dragon-Folly/tess-inner-candidates")[github.com/Dragon-Folly/tess-inner-candidates]]
  ]
  #v(0.35em)
  #pad(x: 1.1cm)[
    #text(9.4pt)[*Abstract.* We searched 2-minute TESS light curves of 5,857 stars for repeating transits, favouring stars with recent data (Sectors 97--109) that the public multi-sector searches of the TESS pipeline do not yet include. This report describes the search, its false-alarm rate and its results. The strongest signal that we studied in detail, around TOI-4298, has its own paper (`paper/paper.pdf`). The second one is a weaker signal around TOI-1892, a G dwarf 97 pc away that already hosts a transiting candidate at 29.35 d. It has a period of $9.55059 plus.minus 0.00003$ d and a depth of $278 plus.minus 30$ ppm, which for a planet means a radius of $1.44 plus.minus 0.11$ #Re. None of 4,000 scrambled copies of its light curve gives a signal as strong, the first four sectors alone predict the dips seen in the last two ($6.1 sigma$), and pixel fits and Gaia DR4 photometry both speak against the nearest star as the source. With the Gaia data the false-positive probability is 0.08%, which would meet the usual limits for validation. We still call it a candidate, because the signal is close to our detection limit (S/N 8), where such probabilities are not reliable. We were not the first to see it, and we credit the earlier sources.]
  ]
]

= Introduction
TESS #cp("ricker") has now returned to much of the sky several times. Every visit adds transits, so planets that used to be lost in the noise become detectable. The mission's own multi-sector searches, run by the Science Processing Operations Center (SPOC; #link(doi("jenkins"))[Jenkins et al. 2016]), were public up to Sector 96 when we did this work, while light curves were public up to Sector 109. Stars observed in Sectors 97--109 therefore have data that no public SPOC multi-sector search had used.

The mission is not the only one searching. Thousands of candidate signals now sit in open repositories, on preprint servers and on ExoFOP, the community's follow-up website, and a signal that is missing from the mission's catalogue is often known elsewhere. We compared every detection with those lists by position and period, and we say below who saw each signal first.

We studied two signals in detail, both near 10 days around stars that already host a transiting candidate near 29 days. The stronger one, around TOI-4298, is the subject of a separate paper, which replaces everything that earlier versions of this report said about that star. This report covers the search itself and the weaker signal, around TOI-1892.

= Data and stars
We used the 2-minute light curves (PDCSAP flux) made by SPOC, from the public copy of the MAST archive on Amazon Web Services, and kept only measurements with a quality flag of zero. We searched three samples:

- *FGK dwarfs.* The 4,000 stars with $T < 12$, $T_"eff" = 4100$--6700 K, radii of 0.5--1.45 $R_dot.o$ and data in Sectors 97--109 for which we expected the new data to help most (11,862 star-sectors).
- *M dwarfs.* 1,561 stars with $T < 12.6$ and $T_"eff" < 4100$ K, at least two sectors of data and at least 15% of them from Sectors 97--109, for which a 1.25 #Re planet on a 3-day orbit should reach a signal-to-noise ratio (S/N) of 7 (7,205 star-sectors).
- *TOI hosts.* 391 hosts of TESS Objects of Interest that have not been retired, with $T < 13$, radii below 1.8 $R_dot.o$, at least two sectors of data and at least 8% of them from Sectors 106--109 (1,800 star-sectors).

Ninety-five stars belong to two samples, which leaves 5,857 different stars. Stellar parameters come from the TESS Input Catalog #cp("stassun"). @stars lists those of TOI-1892.

#figure(placement: none, caption: [The star TOI-1892. Temperature, radius, mass and density are from the TESS Input Catalog; position, distance (from the parallax corrected for its bias) and RUWE (values near 1 mean that a single-star model fits the positions) from Gaia DR4 #cp("gaiadr4").],
  text(8.6pt, table(columns: (1fr, 1fr), align: (left, center), tl,
    [TESS Input Catalog], [TIC 63698669], [Gaia DR4 source], [2315199685663097984],
    [RA, Dec (ICRS)], [00#super[h]20#super[m]39.68#super[s], −33°59′04.1″],
    [_T_ / _V_ (mag)], [9.93 / 10.70], [Distance (pc)], [97.2],
    [$T_"eff"$ (K)], [$5431 plus.minus 125$], [Radius ($R_dot.o$)], [$0.795 plus.minus 0.042$],
    [Mass ($M_dot.o$)], [$0.95 plus.minus 0.12$], [Density (g cm#super[−3])], [$2.66 plus.minus 0.59$],
    [RUWE], [1.02], [TESS sectors], [2, 29, 69, 96, 106, 107], tl))) <stars>

= Search method <method>
*Cleaning.* We removed upward outliers (flares and cosmic rays) more than $4 sigma$ above a running median and never clipped dips. The flux was averaged into 10-minute bins (6 minutes for M dwarfs) and divided by a biweight trend #cp("hippke") with a window of 0.75 d (0.4 d for M dwarfs). We then trimmed both ends of each spacecraft orbit, where scattered light and temperature changes can imitate transits: always the first and last 0.08 d, and up to 1.2 d for as long as the hourly mean stays more than $3.5 sigma$ from zero. In a test on the M-dwarf sample this cut the number of false alarms in 412 scrambled light curves from 14 to 2, while the number of detections in the real data rose from 89 to 95.

*Transit search.* We ran a box least-squares search #cp("kovacs") for periods between 0.5 and 25 d (0.25 and 16 d for M dwarfs) on the frequency grid of #ct("ofir"), with box lengths tied to the density of each star. Up to three signals (four for M dwarfs) were taken per star, masking each before looking for the next. The S/N we quote is the transit depth over its uncertainty, after that uncertainty has been increased for correlated noise #cp("pont") or for the scatter of equally long dips at all other phases, whichever is larger. The signal detection efficiency (SDE) measures how far a peak stands above the rest of the periodogram.

*Selection.* A detection must have S/N > 7 and SDE > 7.5 (8 for M dwarfs) and pass cuts similar to those used for Kepler #cp("thompson"): at least three transits; without the best transit, an S/N above 5 and above 82% of what the remaining transits should give; a duration between 0.25 and 1.25 times that of a central transit; odd and even depths within $3.5 sigma$; at other phases, no dip above 62% and no brightening above 75% of the signal; and fewer than half of the transits within 0.5 d of a data gap.

*Scrambled light curves.* To measure how often noise passes these cuts, we shifted the flux of every sector by a random amount and repeated the whole search. This keeps the noise and the gaps but destroys any signal that repeats from sector to sector. We did this #V.null.total times: twice for every FGK and M dwarf and #V.null.per_star.TOI times for every TOI host, with thousands more for TOI-1892 and TOI-4298.

*Checks.* On the light curves of TOI-1892 and TOI-4298, our reference code agrees with the Astropy implementation #cp("astropy") to 2% in S/N at the best period, and the faster version used for the survey agrees with our reference code to 3%. Run blindly on 12 TOI hosts with 15 to 44 sectors of data, and without the cuts, the search found 20 of 21 known signals, among them TOI-700 b, c, d and e and L 98-59 b, c and d; it missed TOI-2069.01.

The TOIs already known in our samples test the whole procedure. Of 439 with an expected S/N above 15, 410 gave a peak above our limits, 29 of them at a simple multiple or fraction of the listed period, and 369 (84%) also passed the cuts. The odd--even test removed 34 of the 41 lost at that stage, 21 of them because the search had picked half of the true period. Of the 29 without a peak, 14 have a listed period that the light curve does not support, three fell just below our limits, and 12 were outranked by other peaks. The last group includes the planets LTT 1445 A b and TOI-540 b, because the search examined only the three highest peaks of each periodogram.

= What the survey found <survey>
At the lowest thresholds, 514 different signals on 463 stars pass all the cuts, of which the scrambled data predict about #V.null.rows.at("7/7.5").expected to be false alarms (@thresholds).

Of the 514 signals, #V.labels.planet match known planets, #V.labels.at("TOI/CTOI") match TESS or community candidates, #V.labels.TCE match SPOC threshold-crossing events, and #V.labels.at("other list") match other public lists. The remaining #V.labels.unlisted matched nothing automatically. We examined each one (Appendix B): 19 fail a test, five turned out to be listed elsewhere, and four are too weak to claim. The 23 that we drop are about as many as the scrambled data predict. The survey therefore produced no signal that we can both defend and call new. The two systems where we could add most are TOI-4298, which has its own paper, and TOI-1892.

#figure(placement: none, caption: [Survey signals that pass all cuts, at different thresholds. A signal found in two samples counts once under "different". The last column is the number of false alarms to expect among them, from the scrambled light curves. For M dwarfs the first line uses SDE > 8.],
  text(8.6pt, table(columns: (auto, 0.9fr, 0.9fr, 0.9fr, 1.5fr, 1.8fr), align: center, tl,
    table.header([*S/N / SDE*], [*FGK*], [*M*], [*TOI*], [*different*], [*false alarms*]), ml,
    ..V.thresholds.flatten().map(x => [#x]), tl))) <thresholds>

#figure(placement: auto, scope: "parent", image("../figures/false_alarms.pdf", width: 100%), caption: [False alarms. *(a)* Strongest signal in each of 4,000 scrambled light curves of TOI-1892 (grey) and in the real one (blue). *(b)* All survey detections that pass the cuts of @method, and those found in scrambled light curves (orange, pale below a limit). The dashed lines mark the lowest limits of @thresholds. Every star was scrambled 2 or 20 times, so the orange marks outnumber the accidents to expect in the real survey.]) <false>

= TOI-1892
== The star and earlier work
Volunteers of the Planet Hunters TESS project #cp("eisner") noticed a single dip in Sector 2, now called TOI-1892.01. Its period is unknown. The SPOC search of Sectors 1--96 lists one event for this star, at 28.72 d, which pairs that dip with a transit of another object. On 17 December 2026 #ct("tarr") described that second object, TOI-1892.02: transits in Sectors 69, 106 and 107, a period of 29.3513 d and a radius of 2.94 #Re. Their title calls it a planet candidate; in the text they derive a false-positive probability of 0.0011 and regard it as statistically validated. They do not mention a signal near 9.55 d.

That signal appears in two repositories. It is a row (9.550582 d, S/N 8.7) in a table of raw, unvetted detections that #gh("eumemic/exoplanets") released on 8 October 2026. On 13 December #gh("theosteige/astra-exoplanets") measured it (9.55058 d, 312 ppm, 1.47 #Re) and found, as we do, that the pixels disfavour the neighbouring star as the source. They claimed no candidate, because an archive record had already announced another one around this star. We found no other mention on ExoFOP, arXiv, Zenodo or GitHub.

#figure(placement: auto, scope: "parent", image("../figures/lightcurve_toi1892.pdf", width: 100%), caption: [TESS light curve of TOI-1892 before (upper panels) and after (lower panels) removal of the slow trend, in parts per thousand. Triangles mark the transits. Those of TOI-1892.02 in Sectors 69, 106 and 107 are visible by eye; those of the 9.55-d signal are not.]) <lc1892>

#figure(placement: auto, scope: "parent", image("../figures/periodogram_toi1892.pdf", width: 100%), caption: [Periodogram of TOI-1892. *(a)* With TOI-1892.01 and .02 masked, the 9.55-d signal is the highest peak; peaks at half and twice its period are marked. *(b)* With the 9.55-d transits masked as well, nothing significant is left. The dashed line shows the level that the highest peak reaches in 1% of scrambled light curves.]) <pg1892>

#figure(placement: auto, scope: "parent", image("../figures/folded_toi1892.pdf", width: 100%), caption: [Transits of TOI-1892 folded on *(a)* the 9.55-d signal and *(b)* TOI-1892.02, with the joint fit. Local baselines and the other signal have been removed.]) <fold1892>

== Detection and transit fit
The blind search first found TOI-1892.02, at half its true period, and then a signal at 9.5506 d with S/N 8.1 and SDE 11.2. When TOI-1892.01 and .02 are masked, it is the highest peak of the periodogram (@pg1892; S/N 8.3, SDE 12.1). The data cover 15 of its transits.

We fitted this signal and TOI-1892.02 together (@fold1892), with transit shapes from `batman` #cp("kreidberg") sampled with `emcee` #cp("emcee"). Each transit has its own quadratic baseline, over which the fit is marginalised, so the uncertainty of the detrending is part of the quoted errors. Two isolated dips, at 1364.6 (TOI-1892.01) and 4269.4, were masked. We assumed circular orbits, a prior on the stellar density from @stars, and limb-darkening coefficients within about 0.1 of the values of #ct("claret"). @fit gives the results. Leaving out the 9.55-d transits makes the fit worse by $Delta chi^2 = 87.9$. The parameters of TOI-1892.02 agree with those of #ct("tarr").

#figure(placement: none, caption: [Results of the joint fit (medians and 68% ranges). Times are in BJD#sub[TDB] − 2457000. The equilibrium temperature assumes zero albedo and full heat redistribution. $Delta chi^2$ is the penalty for leaving the signal out.],
  text(8.6pt, table(columns: (1.25fr, 1fr, 1fr), align: (left, center, center), tl,
    table.header([], [*9.55-d signal*], [*TOI-1892.02*]), ml,
    ..(([Period (d)], "P"), ([Mid-transit time], "T"), ([Radius ratio $R_p\/R_star$], "k"), ([Depth $(R_p\/R_star)^2$ (ppm)], "depth_#_ppm"), ([Duration (h)], "T14_#_h"), ([Impact parameter], "b"), ([$a\/R_star$], "aR"), ([Inclination (deg)], "inc"), ([*Radius* (#Re)], "Rp"), ([Semi-major axis (au)], "a_#_au"), ([Insolation (Earth = 1)], "S"), ([Equilibrium temp. (K)], "Teq")).map(((lab, k)) => {
      let key(c) = if k.contains("#") { k.replace("#", c) } else { k + "_" + c }
      (lab, m(V.fit1892.at(key("b"))), m(V.fit1892.at(key("c"))))
    }).flatten(),
    [Transits observed], [15], [3], [$Delta chi^2$], [#V.fit1892.dchi2_b], [#V.fit1892.dchi2_c], tl))) <fit>

== Is it a false alarm?
*Scrambled data.* We searched 4,000 scrambled copies of this light curve, half with the 9.55-d transits left in and half with them masked. The highest S/N was 8.17 and the highest SDE 11.2, against 8.34 and 12.1 in the real data (@false\a). In a survey of this size, accidents of that strength do occur: 4 of the #V.null.total scrambled light curves reach S/N 8 and SDE 11 and pass the cuts. In three of them, all FGK dwarfs, just three dips deeper than 1,000 ppm line up. The fourth is TOI-178, where the two deepest dips are real transits of planets f and g, which the survey had not found and masked. The signal of TOI-1892 has 15 shallow transits of equal depth.

*Prediction.* Sectors 2, 29, 69 and 96 alone give 9.55061 d as their best period, at an S/N of only 6.6. The transits this predicts for Sectors 106 and 107 are there, with a depth of $325 plus.minus 54$ ppm ($6.1 sigma$; @vet1892\d), and none of 4,000 random phases is as deep. The same works backwards: within the uncertainty of the period found in Sectors 106 and 107 alone (9.5493 d), the older sectors show a $6.6 sigma$ signal, where 1,000 shifted copies reach at most $5.3 sigma$. We chose this star after seeing all six sectors, so these tests are not fully independent of the detection.

*Individual transits.* All 15 transits have the same depth within their errors ($chi^2 = 6.9$ for 14 degrees of freedom). The five that lie within 0.75 d of a data gap, where instrumental trends are strongest, average $277 plus.minus 41$ ppm and the other ten $283 plus.minus 28$ ppm.

*Sensitivity.* We injected 1,800 artificial transits into the 2-minute data and repeated the search (@inj). At periods below 17 d, 660 of 662 planets larger than 1.8 #Re were detected and 625 also passed the cuts; most of the others had been found at half their period. Between 7 and 13 d we recovered none of 33 planets of 1.1--1.3 #Re, 8 of 22 of 1.3--1.55 #Re, the size of this candidate, and 24 of 25 of 1.55--1.8 #Re. The signal therefore sits at the edge of what these data can show, and its depth may be somewhat overestimated, as is usual for signals found near a threshold.

#figure(placement: auto, scope: "parent", image("../figures/injection_recovery.pdf", width: 100%), caption: [Sensitivity of the search in the light curve of TOI-1892. *(a)* Percentage of artificial transits recovered with S/N above 7.5 and SDE above 8 that pass all cuts. The star marks the 9.55-d signal. *(b)* The same for periods of 7 to 13 d, with the number recovered out of the number injected. The orange band is the radius of the candidate.]) <inj>

#figure(placement: auto, scope: "parent", image("../figures/vetting_toi1892.pdf", width: 100%), caption: [Tests of the 9.55-d signal of TOI-1892. *(a)* Odd and even transits. *(b)* Flux around orbital phase 0.5, where an eclipsing binary could show a second eclipse. *(c)* Depth in each sector; the band is the average. *(d)* The period found in the first four sectors predicts the transits in the last two.]) <vet1892>

== Is it on this star?
We modelled the pixel time series themselves, fitting the pointing, the background and the transit together, and compared the image of the lost light with the TESS point-spread function. The dip lies 5.0″ from the star, a quarter of a TESS pixel (east $+5.0 plus.minus 4.3$″, north $-0.7 plus.minus 2.7$″; @loc\a). The nearest Gaia star that could cause it has $G = 16.4$, lies 18.8″ away and would need eclipses 6 to 7% deep. The data prefer the target by $Delta chi^2 = 17.8$ (17 to 30 for other background models), and none of 400 transits injected on that neighbour gives a value above zero (@loc\b). Taken alone, Sector 69, which has the shallowest transits, prefers an empty spot 40″ away. Four percent of transits injected on the target do the same, so one such sector out of six is not unusual. SOAR speckle images on ExoFOP #cp("ziegler") show no companion within 3″, down to 5.3 mag fainter at 1″.

Gaia's fourth data release #cp("gaiadr4") contains the individual brightness measurements of this neighbour. #ct("panahi") showed how such data identify the source of a TESS signal. Gaia passed over the neighbour twice during predicted transits and found it at 100.0% and 99.5% of its normal brightness, where 92 to 93% would be needed (@gaia). Allowing for the rate of bad readings of this star, the two measurements lower the odds of the neighbour by a factor of about 100. Gaia's positions and velocities of TOI-1892 itself show no sign of a companion star.

#figure(placement: auto, scope: "parent", image("../figures/localisation_toi1892.pdf", width: 82%), caption: [Where the light is lost. *(a)* Position of the dip relative to TOI-1892 (cross), with 68%, 95% and 99.7% regions and Gaia stars (circles). *(b)* Preference for the target over the nearest star that could cause the dip, for transits injected on either star and for the real data (dashed). Positive values favour the target.]) <loc>

#figure(placement: none, image("../figures/gaia_neighbours_toi1892.pdf", width: 100%), caption: [Brightness of the star 18.8″ from TOI-1892 measured by Gaia near predicted transits, and the eclipse needed if this star caused the dips.]) <gaia>

#figure(placement: none, caption: [Tests of the 9.55-d signal of TOI-1892. "Open" means that the test does not settle the question.],
  text(8.2pt, table(columns: (1.15fr, 1.5fr, auto), align: (left, left, center), tl,
    table.header([*Test*], [*Result*], []), ml,
    [Odd and even depths (ppm)], [$301 plus.minus 32$ and $257 plus.minus 34$ ($0.9 sigma$)], [pass],
    [Dip at phase 0.5 (ppm)], [$50 plus.minus 42$ to $100 plus.minus 39$ ($1.2$--$2.6 sigma$)], [pass#super[a]],
    [Spacecraft rhythms], [0.697 orbits of TESS; momentum dumps at least 0.44 d from any transit], [pass],
    [Stellar density from transits (g cm#super[−3])], [#m(V.fit1892.rho_free)\; catalogue $2.66 plus.minus 0.59$], [pass],
    [Same depth in all transits], [$chi^2 = 6.9$ for 14 degrees of freedom], [pass],
    [Same depth in all sectors], [$chi^2 = 2.3$ for 5], [pass],
    [Transits near data gaps (ppm)], [$277 plus.minus 41$ (five); others $283 plus.minus 28$], [pass],
    [Depth in SAP flux (ppm)], [$278 plus.minus 29$], [pass],
    [Centroid shift (millipixel)], [$0.02 plus.minus 0.03$ and $0.01 plus.minus 0.03$], [pass],
    [Nearby stars dipping at the same times], [5.1%; 7.5% at other phases], [pass],
    [Nearest star, TESS pixels], [18.8″ away; matched by 0 of 400 injections], [pass],
    [Nearest star, Gaia], [no fading in 2 measurements], [pass],
    [Scrambled light curves as strong], [0 of 4,000], [pass],
    [Predicts later sectors], [$6.1 sigma$], [pass],
    [False-positive probability], [$0.0008 plus.minus 0.0002$ with Gaia; nearby stars $0.0001$], [*open*#super[b]],
    tl) + align(left, text(7.8pt)[#super[a] The weakest result; see the text. #super[b] Below the limits, but not reliable at this S/N.]))) <tests>

== Is it a planet?
@tests lists the standard tests. Two results need comment.

The flux at phase 0.5 dips by 50--100 ppm, depending on the baseline model (1.2--$2.6 sigma$). Between 0.7% and 14% of other phases give at least as strong a dip, and brightenings of that strength are as common, so noise is a sufficient explanation. It still matters: a planet this small would hide less than 1 ppm when it passes behind the star, so if the dip proved real it would point to a blended eclipsing binary. New data should test it again.

TRICERATOPS #cp("giacalone") weighs planets against eclipsing binaries on the target, on unseen companions and on nearby stars. With the SOAR contrast curve alone we obtain a false-positive probability of $0.024 plus.minus 0.002$, of which $0.008 plus.minus 0.001$ comes from nearby stars. The usual limits for a validated planet are 0.015 and 0.001. With the Gaia measurements of the neighbours, and with the companion stars that Gaia's positions and velocities still allow, the values fall to $0.0008 plus.minus 0.0002$ and $0.0001$.

These numbers would pass. We do not claim validation, for three reasons. The authors of the method warn that it is not reliable at an S/N below 15, and this signal has 8. In a survey of our size one or two accidents of this strength are expected. And the faint dip at phase 0.5 needs better data. For TOI-1892.02 the same method, without Gaia, gives $0.003 plus.minus 0.001$, compatible with the value of #ct("tarr").

= Discussion
*What the signal would be.* A 1.44 #Re planet at 9.55 d would receive 66 times the light that Earth gets from the Sun and would lie below the gap in the radius distribution near 1.5--2 #Re #cp("fulton"), where most planets are thought to be rocky. With about 3.6 Earth masses, as the relations of #ct("chen") suggest, it would move its star by about 1.1 m s#super[−1], within reach only of the most stable spectrographs. The period ratio with TOI-1892.02 is 3.07, near but not in the 3:1 resonance, and a single stellar density explains the durations of both signals, as expected if they orbit the same star.

*How to settle it.* The transits, 280 ppm deep, need a space telescope. TESS is not scheduled to observe the star again before September 2028. ESA's CHEOPS can see it between late July and early November 2027. The predicted times are uncertain by less than 10 minutes throughout 2027 and are listed in the repository (`results/next_transits.csv`).

= Limits of this work
- The 9.55-d signal has an S/N of 8--9, a level at which one or two accidents are expected in the whole survey. The tests make an accident unlikely in this case, but they cannot exclude every instrumental effect.
- Scrambled data measure false alarms from noise. They say nothing about eclipsing binaries.
- We used public data only and took no new observations. The planet radii scale with the catalogue radii of the stars.
- Our check of earlier claims covers public sources up to 25 December 2026. New lists appear almost daily.
- No independent expert has checked the analysis or the code.

= Code, data and statement on the use of AI
The code, the result tables, the figures and the source of this paper are public at #link("https://github.com/Dragon-Folly/tess-inner-candidates")[github.com/Dragon-Folly/tess-inner-candidates]. All input data are public.

The author set the goal of the project and the required steps of the search and the vetting. An AI model (Claude Opus 5.6, Anthropic) chose the targets and the detailed methods, wrote and ran the code, made the figures and drafted this text. The author has not yet completed a check of every step. It should be read as an unreviewed technical report.

This work uses data from the TESS mission, funded by NASA's Science Mission Directorate and obtained from the Mikulski Archive for Space Telescopes; the Exoplanet Follow-up Observation Program website (#link("https://doi.org/10.26134/ExoFOP5")[doi:10.26134/ExoFOP5]) and the NASA Exoplanet Archive, operated by Caltech under contract with NASA; and data from the ESA mission Gaia (#link("https://www.cosmos.esa.int/gaia")[cosmos.esa.int/gaia]), processed by the Gaia Data Processing and Analysis Consortium (DPAC). It also relies on NumPy, SciPy, Numba, Astropy, Matplotlib, wotan, batman, emcee, TRICERATOPS and Typst.

#heading(numbering: none)[References]
#{
  set text(8.2pt); set par(hanging-indent: 1em, justify: false, spacing: 0.5em)
  for (k, r) in refs.pairs().filter(p => p.at(0) in used).sorted(key: p => p.at(1).at(0) + p.at(1).at(1)) [#r.at(2). #link("https://doi.org/" + r.at(3))[doi:#r.at(3)] #parbreak()]
}

#counter(heading).update(0)
#show figure.where(kind: table): set block(breakable: true)
#set heading(numbering: "A.1", supplement: [Appendix])
= Decisions log
#figure(caption: [Main choices and the reasons for them.], kind: table,
  text(8pt, table(columns: (1.1fr, 1.9fr), align: left, tl, table.header([*Choice*], [*Reason*]), ml,
    [SPOC 2-minute PDCSAP flux from the public AWS copy of MAST], [No local files were supplied. This is the best-calibrated TESS product, with the longest coverage, and needs no login.],
    [Stars with data in Sectors 97--109], [They hold data that public SPOC multi-sector searches had not used.],
    [Quality flag = 0 only], [Strict, but it costs few measurements and removes most pointing and scattered-light problems.],
    [Outliers clipped only upwards, at $4 sigma$], [Removes flares and cosmic rays and can never remove a transit.],
    [10-minute bins (6 for M dwarfs)], [Still several points across the shortest expected transit, at a fraction of the computing time.],
    [Biweight trend, 0.75 d (0.4 d)], [At least three times the longest transit expected for a typical star of the sample. Windows from 0.6 to 1.5 d change the S/N of the TOI-1892 signal only between 8.7 and 9.8.],
    [Trimming of orbit ends], [Ramps at the ends of orbits caused most false alarms in scrambled data.],
    [Periods 0.5--25 d (0.25--16 d for M dwarfs)], [Few planets have shorter periods; the upper limit keeps at least three transits in most light curves.],
    [Box lengths from the stellar density], [Avoids unphysical durations, which are mostly noise or binaries.],
    [Thresholds S/N 7, SDE 7.5 (8 for M dwarfs)], [Set with scrambled data (@thresholds).],
    [Depths from the joint fit], [Box depths depend on the detrending; the joint fit carries that uncertainty.],
    [TOI-1892.01 and .02 masked], [Their dips would otherwise raise false peaks at other periods.],
    [Catalogue artefacts removed before the false-positive analysis], [TRICERATOPS counted TIC 63698671 as a neighbour of TOI-1892. The catalogue flags it as an artefact and Gaia does not see it. Keeping it raised the probability from 0.024 to 0.028.],
    [TOI-1892 signal called a candidate], [Its false-positive probability is not reliable at an S/N of 8.], tl)))

*Earlier steps.* Before the survey we tested the method on 12 TOI hosts with long coverage (@method) and looked at 21 SPOC events that are in no TOI list. We claim no signal from either set.

*Mistakes found and corrected.* The first TRICERATOPS run returned a probability of exactly 1 because the flux had been passed relative to 0 and not to 1. A first count of 5,952 stars included 95 stars twice. The limit for M dwarfs was first quoted as SDE 7.5 instead of 8. The first public versions of this report, of the same date, also covered TOI-4298, with the parameters of the star from the TESS Input Catalog; its own paper derives new ones. The very first version gave the recovery rates of known TOIs and of artificial transits before the quality cuts (410 of 439 TOIs instead of 369), left out some limits of the samples and of the M-dwarf search, and counted false alarms from one search pass per scrambled light curve (19 expected instead of 20).

= Signals not matched to a list
#figure(caption: [All survey signals that pass the cuts at the lowest thresholds and matched no list automatically. "Depths differ" means that equal transit depths are rejected with $p < 0.002$.],
  text(7.4pt, table(columns: (auto, auto, auto, auto, auto, 1fr), align: (left, right, right, right, right, left), inset: (x: 2.6pt, y: 2.1pt), tl,
    table.header([*TIC*], [*P (d)*], [*ppm*], [*S/N*], [*SDE*], [*Verdict*]), ml,
    ..V.unlisted.map(r => ([#r.at(0)], [#r.at(1)], [#r.at(2)], [#r.at(3)], [#r.at(4)], [#r.at(6)])).flatten(), tl))) <unl>
@unl lists the 28 signals of @survey that matched no public list automatically, with our verdict on each.

= Other signals recovered
Our search also recovered the signals in @rec, which others reported first. None is claimed here.
#figure(caption: [Independent recoveries, with an earlier source for each.],
  text(8pt, table(columns: (auto, auto, 1fr), align: (left, right, left), tl, table.header([*Star*], [*P (d)*], [*Earlier source*]), ml,
    [TOI-249], [19.093], [#gh("eumemic/exoplanets")],
    [TOI-261], [10.214], [SPOC, ExoFOP],
    [TOI-266], [5.839], [Raj (#zen(24422474)); Doos (#zen(24923376))],
    [TOI-876], [2.143], [Zacharopoulos (#zen(25417624))],
    [TOI-2457], [3.291], [Comte (#zen(23297281))],
    [TOI-2514], [0.572], [Molina (#zen(23508864))],
    [TOI-3494], [2.004], [#gh("eumemic/exoplanets")\; Tschudi (#link("https://arxiv.org/abs/2607.23781")[arXiv:2607.23781])],
    [TOI-4296], [2.001], [Chen (#zen(25535028))],
    [TOI-4297], [6.922], [Daniel (#zen(25210788))],
    [TOI-4706.01], [22.304], [SPOC; ExoFOP lists 736 d],
    [TOI-4998], [24.525], [Zacharopoulos (#zen(25394725))],
    [TOI-6284], [5.245, 7.349], [Brown (#zen(23297362))],
    [TOI-6621], [1.986], [Doos (#zen(24891547)); Chen (#zen(25535028))],
    [TIC 302515524], [10.489], [Claybrook (#zen(25560509))],
    [TIC 305518740], [14.675], [Claybrook (#zen(25560509))],
    [TIC 351339274], [4.225], [Tripp (#zen(23485707))], tl))) <rec>

