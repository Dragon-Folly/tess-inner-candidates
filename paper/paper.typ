// Two inner transiting-planet candidates in the TOI-1892 and TOI-4298 systems
// Compile from the repository root: typst compile --root . paper/paper.typ paper/paper.pdf
#let V = json("values.json")
#let m(s) = eval(s, mode: "markup")
#let Re = $R_"⊕"$
#let refs = (
  ricker: ("Ricker et al.", "2015", [Ricker G. R., Winn J. N., Vanderspek R., et al. 2015, _J. Astron. Telesc. Instrum. Syst._ 1, 014003], "10.1117/1.JATIS.1.1.014003"),
  jenkins: ("Jenkins et al.", "2016", [Jenkins J. M., Twicken J. D., McCauliff S., et al. 2016, _Proc. SPIE_ 9913, 99133E], "10.1117/12.2233418"),
  kovacs: ("Kovács et al.", "2002", [Kovács G., Zucker S., Mazeh T. 2002, _A&A_ 391, 369], "10.1051/0004-6361:20020802"),
  ofir: ("Ofir", "2014", [Ofir A. 2014, _A&A_ 561, A138], "10.1051/0004-6361/201220860"),
  hippke: ("Hippke et al.", "2019", [Hippke M., David T. J., Mulders G. D., Heller R. 2019, _AJ_ 158, 143], "10.3847/1538-3881/ab3984"),
  kreidberg: ("Kreidberg", "2015", [Kreidberg L. 2015, _PASP_ 127, 1161], "10.1086/683602"),
  emcee: ("Foreman-Mackey et al.", "2013", [Foreman-Mackey D., Hogg D. W., Lang D., Goodman J. 2013, _PASP_ 125, 306], "10.1086/670067"),
  stassun: ("Stassun et al.", "2019", [Stassun K. G., Oelkers R. J., Paegert M., et al. 2019, _AJ_ 158, 138], "10.3847/1538-3881/ab3467"),
  gaia: ("Gaia Collaboration", "2023", [Gaia Collaboration, Vallenari A., Brown A. G. A., et al. 2023, _A&A_ 674, A1], "10.1051/0004-6361/202243940"),
  giacalone: ("Giacalone et al.", "2021", [Giacalone S., Dressing C. D., Jensen E. L. N., et al. 2021, _AJ_ 161, 24], "10.3847/1538-3881/abc6af"),
  eisner: ("Eisner et al.", "2021", [Eisner N. L., Barragán O., Lintott C., et al. 2021, _MNRAS_ 501, 4669], "10.1093/mnras/staa3739"),
  tarr: ("Tarr et al.", "2026", [Tarr A. W., Mason I. R., Aigrain S., et al. 2026, _Res. Notes AAS_ 10, 383], "10.3847/2515-5172/aecf6c"),
  ziegler: ("Ziegler et al.", "2020", [Ziegler C., Tokovinin A., Briceño C., et al. 2020, _AJ_ 159, 19], "10.3847/1538-3881/ab55e9"),
  thompson: ("Thompson et al.", "2018", [Thompson S. E., Coughlin J. L., Hoffman K., et al. 2018, _ApJS_ 235, 38], "10.3847/1538-4365/aab4f9"),
  pont: ("Pont et al.", "2006", [Pont F., Zucker S., Queloz D. 2006, _MNRAS_ 373, 231], "10.1111/j.1365-2966.2006.11012.x"),
  lissauer: ("Lissauer et al.", "2012", [Lissauer J. J., Marcy G. W., Rowe J. F., et al. 2012, _ApJ_ 750, 112], "10.1088/0004-637X/750/2/112"),
  claret: ("Claret", "2017", [Claret A. 2017, _A&A_ 600, A30], "10.1051/0004-6361/201629705"),
  fulton: ("Fulton et al.", "2017", [Fulton B. J., Petigura E. A., Howard A. W., et al. 2017, _AJ_ 154, 109], "10.3847/1538-3881/aa80eb"),
  chen: ("Chen & Kipping", "2017", [Chen J., Kipping D. 2017, _ApJ_ 834, 17], "10.3847/1538-4357/834/1/17"),
  astropy: ("Astropy Collaboration", "2022", [Astropy Collaboration, Price-Whelan A. M., Lim P. L., et al. 2022, _ApJ_ 935, 167], "10.3847/1538-4357/ac7c74"),
)
#let doi(k) = "https://doi.org/" + refs.at(k).at(3)
#let ct(k) = link(doi(k))[#refs.at(k).at(0) (#refs.at(k).at(1))]          // Author et al. (year)
#let cp(..ks) = [(#ks.pos().map(k => link(doi(k))[#refs.at(k).at(0) #refs.at(k).at(1)]).join("; "))]    // (Author et al. year)
#let gh(r) = link("https://github.com/" + r)[#r]
#let zen(n) = link("https://zenodo.org/records/" + str(n))[Zenodo #n]
#let tl = table.hline(stroke: 0.8pt)
#let ml = table.hline(stroke: 0.4pt)

#set document(title: "Two inner transiting-planet candidates in the TOI-1892 and TOI-4298 systems", author: "Dragon-Folly", date: datetime(year: 2026, month: 12, day: 25))
#set page(paper: "a4", margin: (x: 1.6cm, top: 1.8cm, bottom: 1.9cm), columns: 2, footer: context [#set text(7.5pt, fill: rgb("#666666")); Not peer reviewed. Produced autonomously by an AI model; see the statement at the end. #h(1fr) #counter(page).display()])
#set columns(gutter: 0.65cm)
#set text(font: "Libertinus Serif", size: 9.6pt, lang: "en")
#set par(justify: true, leading: 0.56em, spacing: 0.72em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => block(above: 1.25em, below: 0.65em, text(11.5pt, weight: "bold", it))
#show heading.where(level: 2): it => block(above: 1.0em, below: 0.5em, text(9.9pt, weight: "bold", it))
#show figure.caption: it => align(left, text(8.4pt, it))
#show figure.where(kind: table): set figure.caption(position: top)
#show figure.where(kind: table): set block(breakable: true)
#show link: set text(fill: rgb("#174a8c"))
#set table(stroke: none, inset: (x: 4pt, y: 2.6pt))
#show table: set par(justify: false)
#show table: set text(hyphenate: false)

#place(top, scope: "parent", float: true, clearance: 1.1em)[
  #align(center)[
    #text(16.5pt, weight: "bold")[Two inner transiting-planet candidates in the TOI-1892 and TOI-4298 systems, from a blind search of 5,857 TESS stars]
    #v(0.25em)
    #text(10.5pt)[Dragon-Folly #h(0.2em) (#link("https://github.com/Dragon-Folly")[github.com/Dragon-Folly])] #h(0.8em) #text(10.5pt)[25 December 2026]
    #v(-0.15em)
    #text(8.6pt, fill: rgb("#444444"))[Search, analysis, code and text were produced autonomously by Claude Opus 5.6, an AI model, at the author's request. Not peer reviewed.]
  ]
  #v(0.35em)
  #pad(x: 1.1cm)[
    #text(9.4pt)[*Abstract.* We searched 2-minute TESS light curves of 5,857 stars for repeating transits, favouring stars with recent data (Sectors 97--109) that the public multi-sector searches of the TESS pipeline do not yet include. We report two signals near 10 days around stars that already host a transiting candidate near 29 days, and the tests we put them through. TOI-1892 is a G dwarf 97 pc away. Its signal is close to our detection limit, with a period of $9.55059 plus.minus 0.00003$ d and a depth of $278 plus.minus 30$ ppm, which for a planet means a radius of $1.44 plus.minus 0.11$ #Re. None of 4,000 scrambled copies of its light curve gives a signal as strong, the first four sectors alone give the same period and predict the dips seen in the last two ($6.1 sigma$), and pixel-level fits favour the target over the nearest star. TOI-4298 lies 125 pc away and has a stronger signal at $9.99501 plus.minus 0.00002$ d, or $2.10 plus.minus 0.13$ #Re. The false-positive probabilities are 2.4% and 0.5%, and a faint star 6″ from TOI-4298 is not fully excluded as the source, so we call both signals planet candidates and not validated planets. We were not the first to see either one: both periods appear in earlier public repositories, which we credit. What we add is an independent detection and one complete set of tests for each. We also confirm a result first shown on ExoFOP, that the outer candidate of TOI-4298 does not keep a constant period.]
  ]
]

= Introduction
TESS #cp("ricker") has now returned to much of the sky several times. Every visit adds transits, so planets that used to be lost in the noise become detectable. The mission's own multi-sector searches, run by the Science Processing Operations Center (SPOC; #link(doi("jenkins"))[Jenkins et al. 2016]), were public up to Sector 96 when we did this work, while light curves were public up to Sector 109. Stars observed in Sectors 97--109 therefore have data that no public SPOC multi-sector search had used.

The mission is not the only one searching. Thousands of candidate signals now sit in open repositories, on preprint servers and on ExoFOP, the community's follow-up website, and a signal that is missing from the mission's catalogue is often known elsewhere. We compared every detection with those lists by position and period, and we say below who saw each signal first.

The two systems in this paper look alike. Each has a known transiting candidate with a period near 29 days, and each shows a second, weaker signal near 10 days. Both inner signals had been listed before, and others had already done parts of the tests below. This paper adds an independent detection and one complete, documented set of tests for each.

= Data and stars
We used the 2-minute light curves (PDCSAP flux) made by SPOC, from the public copy of the MAST archive on Amazon Web Services, and kept only measurements with a quality flag of zero. We searched three samples:

- *FGK dwarfs.* The 4,000 stars with $T < 12$, $T_"eff" = 4100$--6700 K, radii of 0.5--1.45 $R_dot.o$ and data in Sectors 97--109 for which we expected the new data to help most (11,862 star-sectors).
- *M dwarfs.* 1,561 stars with $T < 12.6$ and $T_"eff" < 4100$ K, at least two sectors of data and at least 15% of them from Sectors 97--109, for which a 1.25 #Re planet on a 3-day orbit should reach a signal-to-noise ratio (S/N) of 7 (7,205 star-sectors).
- *TOI hosts.* 391 hosts of TESS Objects of Interest that have not been retired, with $T < 13$, radii below 1.8 $R_dot.o$, at least two sectors of data and at least 8% of them from Sectors 106--109 (1,800 star-sectors).

Ninety-five stars belong to two samples, which leaves 5,857 different stars. Stellar parameters come from the TESS Input Catalog #cp("stassun"). @stars lists those of the two hosts discussed here.

#figure(placement: auto, caption: [The two host stars. Temperature, radius, mass and density are from the TESS Input Catalog; position, distance and RUWE (how well a single-star model fits the astrometry; values near 1 are good) from Gaia DR3 #cp("gaia").],
  text(8.6pt, table(columns: (auto, 1fr, 1fr), align: (left, center, center), tl,
    table.header[][*TOI-1892*][*TOI-4298*], ml,
    [TIC], [63698669], [146282666],
    [RA (ICRS)], [00#super[h]20#super[m]39.68#super[s]], [02#super[h]23#super[m]57.16#super[s]],
    [Dec (ICRS)], [−33°59′04.1″], [−34°06′35.8″],
    [_T_ / _V_ (mag)], [9.93 / 10.70], [9.13 / 9.64],
    [Distance (pc)], [97.4], [125.1],
    [$T_"eff"$ (K)], [$5431 plus.minus 125$], [$6090 plus.minus 133$],
    [Radius ($R_dot.o$)], [$0.795 plus.minus 0.042$], [$1.221 plus.minus 0.057$],
    [Mass ($M_dot.o$)], [$0.95 plus.minus 0.12$], [$1.14 plus.minus 0.15$],
    [Density (g cm#super[−3])], [$2.66 plus.minus 0.59$], [$0.88 plus.minus 0.20$],
    [RUWE], [1.14], [1.04],
    [TESS sectors], [2, 29, 69, 96, 106, 107], [3, 30, 104--107], tl))) <stars>

= Search method <method>
*Cleaning.* We removed upward outliers (flares and cosmic rays) more than $4 sigma$ above a running median and never clipped dips. The flux was averaged into 10-minute bins (6 minutes for M dwarfs) and divided by a biweight trend #cp("hippke") with a window of 0.75 d (0.4 d for M dwarfs). We then trimmed both ends of each spacecraft orbit, where scattered light and temperature changes can imitate transits: always the first and last 0.08 d, and up to 1.2 d for as long as the hourly mean stays more than $3.5 sigma$ from zero. In a test on the M-dwarf sample this cut the number of false alarms in 412 scrambled light curves from 14 to 2, while the number of detections in the real data rose from 89 to 95.

*Transit search.* We ran a box least-squares search #cp("kovacs") for periods between 0.5 and 25 d (0.25 and 16 d for M dwarfs) on the frequency grid of #ct("ofir"), with box lengths tied to the density of each star. Up to three signals (four for M dwarfs) were taken per star, masking each before looking for the next. The S/N we quote is the transit depth over its uncertainty, after that uncertainty has been increased for correlated noise #cp("pont") or for the scatter of equally long dips at all other phases, whichever is larger. The signal detection efficiency (SDE) measures how far a peak stands above the rest of the periodogram.

*Selection.* A detection must have S/N > 7 and SDE > 7.5 (8 for M dwarfs) and pass cuts similar to those used for Kepler #cp("thompson"): at least three transits; without the best transit, an S/N above 5 and above 82% of what the remaining transits should give; a duration between 0.25 and 1.25 times that of a central transit; odd and even depths within $3.5 sigma$; at other phases, no dip above 62% and no brightening above 75% of the signal; and fewer than half of the transits within 0.5 d of a data gap.

*Scrambled light curves.* To measure how often noise passes these cuts, we shifted the flux of every sector by a random amount and repeated the whole search. This keeps the noise and the gaps but destroys any signal that repeats from sector to sector. We did this #V.null.total times: twice for every FGK and M dwarf and #V.null.per_star.TOI times for every TOI host, with thousands more for the two stars discussed below.

*Checks.* On the light curves of the two stars below, our reference code agrees with the Astropy implementation #cp("astropy") to 2% in S/N at the best period, and the faster version used for the survey agrees with our reference code to 3%. Run blindly on 12 TOI hosts with 15 to 44 sectors of data, and without the cuts, the search found 20 of 21 known signals, among them TOI-700 b, c, d and e and L 98-59 b, c and d; it missed TOI-2069.01.

The TOIs already known in our samples test the whole procedure. Of 439 with an expected S/N above 15, 410 gave a peak above our limits, 29 of them at a simple multiple or fraction of the listed period, and 369 (84%) also passed the cuts. The odd--even test removed 34 of the 41 lost at that stage, 21 of them because the search had picked half of the true period. Of the 29 without a peak, 14 have a listed period that the light curve does not support, three fell just below our limits, and 12 were outranked by other peaks. The last group includes the planets LTT 1445 A b and TOI-540 b, because the search examined only the three highest peaks of each periodogram.

= What the survey found <survey>
At the lowest thresholds, 514 different signals on 463 stars pass all the cuts, of which the scrambled data predict about #V.null.rows.at("7/7.5").expected to be false alarms (@thresholds).

Of the 514 signals, #V.labels.planet match known planets, #V.labels.at("TOI/CTOI") match TESS or community candidates, #V.labels.TCE match SPOC threshold-crossing events, and #V.labels.at("other list") match other public lists. The remaining #V.labels.unlisted matched nothing automatically. We examined each one (Appendix B): 19 fail a test, five turned out to be listed elsewhere, and four are too weak to claim. The 23 that we drop are about as many as the scrambled data predict. The survey therefore produced no signal that we can both defend and call new. The two systems below are the ones where we could add most.

#figure(placement: auto, caption: [Survey signals that pass all cuts, at different thresholds. A signal found in two samples counts once under "different". The last column is the number of false alarms to expect among them, from the scrambled light curves. For M dwarfs the first line uses SDE > 8.],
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

We fitted this signal and TOI-1892.02 together (@fold1892), with transit shapes from `batman` #cp("kreidberg") sampled with `emcee` #cp("emcee"). Each transit has its own quadratic baseline, over which the fit is marginalised, so the uncertainty of the detrending is part of the quoted errors. Two isolated dips were masked in each light curve: at 1364.6 (TOI-1892.01) and 4269.4 for TOI-1892, and at 2116.5 and 4236.9 for TOI-4298. We assumed circular orbits, a prior on the stellar density from @stars, and limb-darkening coefficients within about 0.1 of the values of #ct("claret"). @fit gives the results. Leaving out the 9.55-d transits makes the fit worse by $Delta chi^2 = 87.9$. The parameters of TOI-1892.02 agree with those of #ct("tarr").

#figure(placement: auto, scope: "parent", caption: [Results of the joint fits (medians and 68% ranges). Times are in BJD#sub[TDB] − 2457000. The equilibrium temperature assumes zero albedo and full heat redistribution. For TOI-4298.01 the period was fixed and every transit time was free (@ttv). $Delta chi^2$ is the penalty for leaving the signal out.],
  text(8.8pt, table(columns: (1.35fr, 1fr, 1fr, 1fr, 1fr), align: (left, center, center, center, center), tl,
    table.header([], [*TOI-1892, 9.55 d*], [*TOI-1892.02*], [*TOI-4298, 9.995 d*], [*TOI-4298.01*]), ml,
    ..(([Period (d)], "P"), ([Mid-transit time], "T"), ([Radius ratio $R_p\/R_star$], "k"), ([Depth $(R_p\/R_star)^2$ (ppm)], "depth_#_ppm"), ([Duration, first to last contact (h)], "T14_#_h"), ([Impact parameter], "b"), ([$a\/R_star$], "aR"), ([Inclination (deg)], "inc"), ([*Radius* (#Re)], "Rp"), ([Semi-major axis (au)], "a_#_au"), ([Insolation (Earth = 1)], "S"), ([Equilibrium temperature (K)], "Teq")).map(((lab, k)) => {
      let key(c) = if k.contains("#") { k.replace("#", c) } else { k + "_" + c }
      (lab, m(V.fit1892.at(key("b"))), m(V.fit1892.at(key("c"))), m(V.fit4298.at(key("b"))), m(V.fit4298.at(key("c"))))
    }).flatten(),
    [Transits observed], [15], [3], [13], [6],
    [$Delta chi^2$], [#V.fit1892.dchi2_b], [#V.fit1892.dchi2_c], [#V.fit4298.dchi2_b], [#V.fit4298.dchi2_c], tl))) <fit>

== Is it a false alarm?
*Scrambled data.* We searched 4,000 scrambled copies of this light curve, half with the 9.55-d transits left in and half with them masked. The highest S/N was 8.17 and the highest SDE 11.2, against 8.34 and 12.1 in the real data (@false\a). In a survey of this size, accidents of that strength do occur: 4 of the #V.null.total scrambled light curves reach S/N 8 and SDE 11 and pass the cuts. In three of them, all FGK dwarfs, just three dips deeper than 1,000 ppm line up. The fourth is TOI-178, where the two deepest dips are real transits of planets f and g, which the survey had not found and masked. The signal of TOI-1892 has 15 shallow transits of equal depth.

*Prediction.* Sectors 2, 29, 69 and 96 alone give 9.55061 d as their best period, at an S/N of only 6.6. The transits this predicts for Sectors 106 and 107 are there, with a depth of $325 plus.minus 54$ ppm ($6.1 sigma$; @vet1892\d), and none of 4,000 random phases is as deep. The same works backwards: within the uncertainty of the period found in Sectors 106 and 107 alone (9.5493 d), the older sectors show a $6.6 sigma$ signal, where 1,000 shifted copies reach at most $5.3 sigma$. We chose this star after seeing all six sectors, so these tests are not fully independent of the detection.

*Individual transits.* All 15 transits have the same depth within their errors ($chi^2 = 6.9$ for 14 degrees of freedom). The five that lie within 0.75 d of a data gap, where instrumental trends are strongest, average $277 plus.minus 41$ ppm and the other ten $283 plus.minus 28$ ppm.

*Sensitivity.* We injected 1,800 artificial transits into the 2-minute data and repeated the search (@inj). At periods below 17 d, 660 of 662 planets larger than 1.8 #Re were detected and 625 also passed the cuts; most of the others had been found at half their period. Between 7 and 13 d we recovered none of 33 planets of 1.1--1.3 #Re, 8 of 22 of 1.3--1.55 #Re, the size of this candidate, and 24 of 25 of 1.55--1.8 #Re. The signal therefore sits at the edge of what these data can show, and its depth may be somewhat overestimated, as is usual for signals found near a threshold.

#figure(placement: auto, scope: "parent", image("../figures/injection_recovery.pdf", width: 100%), caption: [Sensitivity of the search in the light curve of TOI-1892. *(a)* Percentage of artificial transits recovered with S/N above 7.5 and SDE above 8 that pass all cuts. The star marks the 9.55-d signal. *(b)* The same for periods of 7 to 13 d, with the number recovered out of the number injected. The orange band is the radius of the candidate.]) <inj>

#figure(placement: auto, scope: "parent", image("../figures/vetting_toi1892.pdf", width: 100%), caption: [Tests of the 9.55-d signal of TOI-1892. *(a)* Odd and even transits. *(b)* Flux around orbital phase 0.5, where an eclipsing binary could show a second eclipse. *(c)* Depth in each sector; the band is the average. *(d)* The period found in the first four sectors predicts the transits in the last two.]) <vet1892>

== Is it on this star?
We modelled the pixel time series themselves, fitting the pointing, the background and the transit together, and compared the image of the lost light with the TESS point-spread function. The dip lies 5.0″ from the star, a quarter of a TESS pixel (east $+5.0 plus.minus 4.3$″, north $-0.7 plus.minus 2.7$″; @loc\a). The nearest Gaia star that could cause it has $G = 16.4$, lies 18.8″ away and would need eclipses 5.5% deep. The data prefer the target by $Delta chi^2 = 17.8$ (17 to 30 for other background models), and none of 400 transits injected on that neighbour gives a value above zero (@loc\b). Taken alone, Sector 69, which has the shallowest transits, prefers an empty spot 40″ away. Four percent of transits injected on the target do the same, so one such sector out of six is not unusual. SOAR speckle images on ExoFOP #cp("ziegler") show no companion within 3″, down to 5.3 mag fainter at 1″.

#figure(placement: auto, scope: "parent", image("../figures/localisation.pdf", width: 82%), caption: [Where the light is lost. *(a, c)* Position of the dip relative to the target (cross), with 68%, 95% and 99.7% regions and Gaia stars (circles). *(b, d)* Preference for the target over the nearest star that could cause the dip, for transits injected on either star and for the real data (dashed). Positive values favour the target.]) <loc>

#figure(placement: auto, scope: "parent", caption: [Tests of the two inner signals. "Open" means that the test does not settle the question.],
  text(8.7pt, table(columns: (1.35fr, 1.7fr, auto, 1.7fr, auto), align: (left, left, center, left, center), tl,
    table.header([*Test*], [*TOI-1892, 9.55 d*], [], [*TOI-4298, 9.995 d*], []), ml,
    [Odd and even depths (ppm)], [$301 plus.minus 32$ and $257 plus.minus 34$ ($0.9 sigma$)], [pass], [$241 plus.minus 20$ and $276 plus.minus 22$ ($1.2 sigma$)], [pass],
    [Dip at phase 0.5 (ppm)], [$50 plus.minus 42$ to $100 plus.minus 39$ ($1.2$--$2.6 sigma$)], [pass#super[a]], [$33 plus.minus 26$ to $41 plus.minus 29$ ($1.3$--$1.6 sigma$)], [pass],
    [Spacecraft rhythms], [0.697 orbits of TESS; momentum dumps at least 0.44 d from any transit], [pass], [0.730 orbits; dumps at least 0.27 d away], [pass],
    [Stellar density from transits (g cm#super[−3])], [#m(V.fit1892.rho_free)\; catalogue $2.66 plus.minus 0.59$], [pass], [#m(V.fit4298.rho_free)\; catalogue $0.88 plus.minus 0.20$], [pass],
    [Same depth in all transits], [$chi^2 = 6.9$ for 14 degrees of freedom], [pass], [$chi^2 = 5.8$ for 12], [pass],
    [Same depth in all six sectors], [$chi^2 = 2.3$ for 5], [pass], [$chi^2 = 0.5$ for 5], [pass],
    [Transits near data gaps (ppm)], [$277 plus.minus 41$ (five); others $283 plus.minus 28$], [pass], [$232 plus.minus 37$ (two); others $261 plus.minus 16$], [pass],
    [Depth in uncorrected (SAP) flux (ppm)], [$278 plus.minus 29$], [pass], [$240 plus.minus 19$], [pass],
    [Centroid shift, column and row (millipixel)], [$0.02 plus.minus 0.03$ and $0.01 plus.minus 0.03$], [pass], [$0.02 plus.minus 0.02$ and $0.00 plus.minus 0.02$], [pass],
    [Nearby stars dipping at the same times], [5.1%; 7.5% at other phases], [pass], [4.7%; 5.2% at other phases], [pass],
    [Nearest star that could cause it], [18.8″ away; matched by 0 of 400 injections], [pass], [6.0″ away; matched by 1.8% of 400 injections], [*open*],
    [Scrambled light curves as strong], [0 of 4,000], [pass], [0 of 1,000], [pass],
    [Seen in sectors not used to find it], [$6.1 sigma$], [pass], [$7.4 sigma$ (period adjusted within its error)], [pass],
    [False-positive probability], [$0.024 plus.minus 0.002$; nearby stars $0.008 plus.minus 0.001$], [*open*], [$0.005 plus.minus 0.001$; nearby stars $0.0011 plus.minus 0.0003$], [*open*],
    tl) + align(left, text(8pt)[#super[a] The weakest result; see the text.]))) <tests>

== Is it a planet?
@tests lists the standard tests. Two results need comment.

The flux at phase 0.5 dips by 50--100 ppm, depending on the baseline model (1.2--$2.6 sigma$). Between 0.7% and 14% of other phases give at least as strong a dip, and brightenings of that strength are as common, so noise is a sufficient explanation. It still matters: a planet this small would hide less than 1 ppm when it passes behind the star, so if the dip proved real it would point to a blended eclipsing binary. New data should test it again.

TRICERATOPS #cp("giacalone") weighs planets against eclipsing binaries on the target, on unseen companions and on nearby stars. With the SOAR contrast curve we obtain a false-positive probability of $0.024 plus.minus 0.002$, of which $0.008 plus.minus 0.001$ comes from nearby stars. The usual limits for a validated planet are 0.015 and 0.001. Most of the rest (0.015) is a planet that orbits an undetected companion star. The pixel test already disfavours the nearby star, and stars with several transiting objects have fewer false positives #cp("lissauer")\; allowing for either would bring the value close to or below the limit. We do not claim validation on that basis, because at this S/N the shape of the transit is poorly known and the result depends on it. For TOI-1892.02 the same method gives $0.003 plus.minus 0.001$, compatible with the value of #ct("tarr").

= TOI-4298
== The star and earlier work
TOI-4298.01 was listed by TESS with a period of 722 d, from two dips in Sectors 3 and 30. The new sectors show that it repeats every 28.9 d, as #gh("kevinlizarazo/tess-hunt") and ExoFOP user _basayodelcastillo_ both reported before us.

The 9.995-d signal is also known. #gh("eumemic/exoplanets") listed it as a candidate on 8 October 2026, with a warning that a close neighbour could produce it. #gh("kevinlizarazo/tess-hunt") made the most complete study so far: it found a false-positive probability of 0.029 and kept the signal on hold because of that neighbour. Daniel (#zen(25210788)) also recovered the signal, and #gh("byrohan/wonder") checked the pixels and left the host star open. This section is one more independent check.

The catalogue describes the star as a late F dwarf. A fit to a CHIRON spectrum on ExoFOP gives a cooler star with a much lower gravity (5,390 K, $log g = 3.24$). Such a low gravity does not fit the brightness and distance of the star, as the tess-hunt study also notes. If only the lower temperature were right, the star would measure 1.56 $R_dot.o$ and the radii of both candidates would rise by 28%.

== Results
The survey found the signal with S/N 11.8 and SDE 14.6. It is the highest peak once TOI-4298.01 is masked (@pg4298; S/N 11.5, SDE 16.4). The light curve (@lc4298) covers 13 transits. The joint fit (@fold4298, @fit) gives a radius of $2.10 plus.minus 0.13$ #Re. None of 1,000 scrambled light curves exceeds S/N 8.2. Sectors 104--107 alone give a period of 9.9923 d with S/N 9.8, and within the uncertainty of that period Sectors 3 and 30 contain the signal at 9.99498 d and $7.4 sigma$; 1,000 shifted copies reach at most $6.8 sigma$. Sectors 3 and 30 are too short to find it on their own.

In the detrended light curve the odd and even transits differ by 2--$3 sigma$. The cause is the last transit, which overlaps one of TOI-4298.01. When both are fitted together the depths agree to $1.2 sigma$ (@vet4298\a).

The main doubt is a star of $G = 15.7$ only 6.0″ away. It could cause the signal if it had eclipses 9.4% deep. The dip lies 1.4″ from the target (@loc\c) and the data prefer the target by $Delta chi^2 = 6.4$, but 1.8% of transits injected on the neighbour look at least as good, so it is disfavoured and not excluded. SOAR images reach only 3″ and do not help here. The false-positive probability is $0.005 plus.minus 0.001$; the share of nearby stars, $0.0011 plus.minus 0.0003$, sits right on the limit for validation.

#figure(placement: auto, scope: "parent", image("../figures/periodogram_toi4298.pdf", width: 100%), caption: [As @pg1892, for TOI-4298.]) <pg4298>
#figure(placement: auto, scope: "parent", image("../figures/folded_toi4298.pdf", width: 100%), caption: [As @fold1892, for TOI-4298. The transits of TOI-4298.01 are aligned on their individual mid-transit times.]) <fold4298>
#figure(placement: auto, scope: "parent", image("../figures/vetting_toi4298.pdf", width: 100%), caption: [As @vet1892, for the 9.995-d signal of TOI-4298. In *(d)*, the period was found in Sectors 104--107 and refined within its error to recover the signal in Sectors 3 and 30.]) <vet4298>

== The outer candidate does not keep time <ttv>
The six transits of TOI-4298.01 do not follow a constant period (@timing). ExoFOP user _basayodelcastillo_ showed this on 2 December 2026, and we confirm it. A constant period fitted to our times gives $chi^2 = 80$ for 4 degrees of freedom, and between 73 and 105 in eight combinations of baseline model and flux type.

The four recent transits agree with one another. The two early ones cannot both fit: if the period is constant, either the Sector 30 transit came 3.0 h too early ($chi^2 = 4.0$ for the other five, 3 degrees of freedom) or the Sector 3 transit came 4.0 h too late ($chi^2 = 4.8$). The data cannot tell which. Both transits are seen from start to end and almost none of their measurements are flagged; the closest momentum dump is 7 h from the middle of the Sector 3 transit. The pull of another planet could cause shifts of this size, but six transits are too few to say more. Predictions for this object should allow for several hours of drift.

#figure(placement: auto, scope: "parent", image("../figures/timing_toi4298.pdf", width: 100%), caption: [The six transits of TOI-4298.01 against the best constant period, 28.8964 d (dashed lines). Black points are 1-hour averages, orange curves the joint fit. Numbers give the measured minus the predicted time.]) <timing>

= Discussion
*What the signals would be.* A 1.44 #Re planet at 9.55 d would receive 66 times the light that Earth gets from the Sun and would lie below the gap in the radius distribution near 1.5--2 #Re #cp("fulton"), where most planets are thought to be rocky. The 2.10 #Re candidate of TOI-4298 lies just above the gap. If they weigh about 3.6 and 5 Earth masses, as the relations of #ct("chen") suggest for a rocky and a volatile-rich planet, their stars would move by about 1.1 and 1.4 m s#super[−1], within reach only of the most stable spectrographs.

*The systems.* The period ratios are 3.07 for TOI-1892 and 2.89 for TOI-4298, near but not in the 3:1 resonance. For TOI-1892 the two orbits would be about 30 mutual Hill radii apart, which is comfortably stable. In both systems a single stellar density explains the durations of both signals, as expected if they orbit the same star.

*How to settle it.* For TOI-4298 one night may be enough: a 1-metre telescope that separates stars 6″ apart can check whether the faint neighbour shows a 9% eclipse at the predicted time. For TOI-1892 the same test applies to the star 18.8″ away (5.5%). The transits themselves, 250--280 ppm deep, need a space telescope such as CHEOPS, or more TESS data. The predicted times are uncertain by less than 10 minutes throughout 2027 and are listed in the repository (`results/next_transits.csv`).

= Limits of this work
- The 9.55-d signal has an S/N of 8--9, a level at which one or two accidents are expected in the whole survey. The tests make an accident unlikely in this case, but they cannot exclude every instrumental effect.
- Scrambled data measure false alarms from noise. They say nothing about eclipsing binaries.
- We used public data only and took no new observations. The planet radii scale with the catalogue radii of the stars.
- Our check of earlier claims covers public sources up to 25 December 2026. New lists appear almost daily.
- No person has checked the analysis or the code independently.

= Code, data and statement on the use of AI
The code, the result tables, the figures and the source of this paper are public at #link("https://github.com/Dragon-Folly/tess-inner-candidates")[github.com/Dragon-Folly/tess-inner-candidates]. All input data are public.

An AI model (Claude Opus 5.6, Anthropic) chose the targets, wrote and ran the code, made the figures and wrote this text, in one session and without human review of the intermediate steps. It should be read as an unreviewed technical report.

This work uses data from the TESS mission, funded by NASA's Science Mission Directorate and obtained from the Mikulski Archive for Space Telescopes; the Exoplanet Follow-up Observation Program website (#link("https://doi.org/10.26134/ExoFOP5")[doi:10.26134/ExoFOP5]) and the NASA Exoplanet Archive, operated by Caltech under contract with NASA; and data from the ESA mission Gaia. It also relies on NumPy, SciPy, Numba, Astropy, Matplotlib, wotan, batman, emcee, TRICERATOPS and Typst.

#heading(numbering: none)[References]
#{
  set text(8.2pt); set par(hanging-indent: 1em, justify: false, spacing: 0.5em)
  for (k, r) in refs.pairs().sorted(key: p => p.at(1).at(0) + p.at(1).at(1)) [#r.at(2). #link("https://doi.org/" + r.at(3))[doi:#r.at(3)] #parbreak()]
}

#counter(heading).update(0)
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
    [TOI-1892.01, .02 and TOI-4298.01 masked], [Their dips would otherwise raise false peaks at other periods.],
    [Catalogue artefacts removed before the false-positive analysis], [TRICERATOPS counted TIC 63698671 as a neighbour of TOI-1892. The catalogue flags it as an artefact and Gaia does not see it. Keeping it raised the probability from 0.024 to 0.028.],
    [Both signals called candidates], [The false-positive limits for validation are not met.], tl)))

*Earlier steps.* Before the survey we tested the method on 12 TOI hosts with long coverage (@method) and looked at 21 SPOC events that are in no TOI list. We claim no signal from either set.

*Mistakes found and corrected.* The first TRICERATOPS run returned a probability of exactly 1 because the flux had been passed relative to 0 and not to 1. A first count of 5,952 stars included 95 stars twice. The limit for M dwarfs was first quoted as SDE 7.5 instead of 8. We first blamed the timing anomaly of TOI-4298.01 on its Sector 30 transit alone, although Sector 3 could equally be the odd one. The first public version of this paper, of the same date, gave the recovery rates of known TOIs and of artificial transits before the quality cuts (410 of 439 TOIs instead of 369), left out some limits of the samples and of the M-dwarf search, and counted false alarms from one search pass per scrambled light curve (19 expected instead of 20).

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

#figure(placement: auto, scope: "parent", image("../figures/lightcurve_toi4298.pdf", width: 100%), caption: [As @lc1892, for TOI-4298. In Sector 107 the last transits of both signals overlap. Two further single dips, at 2116.5 and 4236.9, are explained by neither.]) <lc4298>
