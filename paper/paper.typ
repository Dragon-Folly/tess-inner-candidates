// Two sub-Neptunes around the metal-poor star TOI-4298, validated with Gaia DR4 photometry
// Compile from the repository root: typst compile --root . paper/paper.typ paper/paper.pdf
#import "refs.typ": refs
#let V = json("values.json")
#let m(s) = eval(s, mode: "markup")
#let Re = $R_"⊕"$
#let used = ("agol", "astropy", "buchhave", "casagrande", "chen", "choi", "claret", "dotter", "emcee", "fulton", "gaiadr4", "giacalone", "hippke", "jenkins", "kovacs", "kreidberg", "lissauer", "lithwick", "moe", "panahi", "rein", "ricker", "stassun", "tayar", "ziegler")
#let doi(k) = "https://doi.org/" + refs.at(k).at(3)
#let ct(k) = link(doi(k))[#refs.at(k).at(0) (#refs.at(k).at(1))]          // Author et al. (year)
#let cp(..ks) = [(#ks.pos().map(k => link(doi(k))[#refs.at(k).at(0) #refs.at(k).at(1)]).join("; "))]    // (Author et al. year)
#let gh(r) = link("https://github.com/" + r)[#r]
#let zen(n) = link("https://zenodo.org/records/" + str(n))[Zenodo #n]
#let tl = table.hline(stroke: 0.8pt)
#let ml = table.hline(stroke: 0.4pt)

#set document(title: "Two sub-Neptunes around the metal-poor star TOI-4298, validated with Gaia DR4 photometry", author: "Vir Karu", date: datetime(year: 2026, month: 12, day: 25))
#set page(paper: "a4", margin: (x: 1.6cm, top: 1.8cm, bottom: 1.9cm), columns: 2, footer: context [#set text(7.5pt, fill: rgb("#666666")); Draft, not peer reviewed. Prepared with an AI model; see the statement at the end. #h(1fr) #counter(page).display()])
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
    #text(16.5pt, weight: "bold")[Two sub-Neptunes around the metal-poor star TOI-4298, validated with Gaia DR4 photometry]
    #v(0.25em)
    #text(11pt)[Vir Karu]
    #v(-0.15em)
    #text(8.8pt, fill: rgb("#444444"))[Draft of 25 December 2026 #h(0.6em)·#h(0.6em) code, data and contact: #link("https://github.com/Dragon-Folly/tess-inner-candidates")[github.com/Dragon-Folly/tess-inner-candidates]]
  ]
  #v(0.35em)
  #pad(x: 1.1cm)[
    #text(9.4pt)[*Abstract.* TOI-4298 (HD 14989) is a star of magnitude $V = 9.6$ at a distance of 125 pc. TESS data contain two transit-like signals from it, with periods of 9.995 d and 28.9 d. So far neither could be accepted as a planet, because a star of $G = 15.7$ lies only 6.0″ away, and eclipses of that star with a depth of 7 to 12% would explain the signals. Brightness measurements in Gaia's fourth data release now exclude this. Gaia observed the neighbour nine times during transits of the inner planet and measured an eclipse depth of $-0.06 plus.minus 0.14$%. Two of these measurements, and three during a transit of the outer planet, were made while TESS was recording the same transits. Gaia's positions and velocities, together with a speckle image, exclude nearly all unseen companion stars that could mimic a planet. The false-positive probability falls below 0.01% for both signals, and we regard both as statistically validated planets. New stellar parameters make the host an old, metal-poor star (#m(V.star.mass) $M_dot.o$, #m(V.star.radius) $R_dot.o$, $["Fe/H"] = -0.5$). TOI-4298 b has a radius of #m(V.fit4298.Rp_b) #Re and TOI-4298 c of #m(V.fit4298.Rp_c) #Re. The transits of c deviate by hours from a constant period, as reported before, and planet b is too light to cause this. Two isolated dips may point to a third planet but are not enough to claim one.]
  ]
]

= Introduction
TESS #cp("ricker") finds planets by the small, repeated dips in starlight that they cause when they cross their star. Its pixels are 21″ wide, so light from faint neighbours is mixed into the light of the star under study. A dip of 0.03% in a bright star can then be the deep eclipse of a faint binary star beside it. This has to be excluded before a signal can be called a planet.

TOI-4298 is a good example. TESS listed one planet candidate, TOI-4298.01, from two dips in Sectors 3 and 30, with a period of 722 d. New data from Sectors 104--107 show that it repeats every 28.9 d, as #gh("kevinlizarazo/tess-hunt") and ExoFOP user _basayodelcastillo_ both reported before us. The same data contain a second signal at 9.995 d. #gh("eumemic/exoplanets") listed it as a candidate on 8 October 2026 and warned that a close neighbour could produce it. The tess-hunt project made the most complete study. Its signal passed almost every test but stayed on hold, because TESS cannot separate the target from a star of $G = 15.7$ only 6.0″ away. Daniel (#zen(25210788)) also recovered the signal, and #gh("byrohan/wonder") examined the pixels and left the host star open.

On 2 December 2026 the fourth data release of ESA's Gaia mission #cp("gaiadr4") made public the individual brightness measurements of nearly all its sources. Gaia separates stars that TESS blends. If Gaia happens to observe a neighbour during a transit, it shows directly whether that neighbour is the source. #ct("panahi") introduced this test and used Gaia data that were not yet public to confirm or reject TESS candidates. We apply it to both signals of TOI-4298 and combine it with limits on unseen companions from Gaia's positions and velocities.

= Data
*TESS.* We used the 2-minute light curves of Sectors 3, 30 and 104--107 (PDCSAP flux; #link(doi("jenkins"))[Jenkins et al. 2016]) from the public MAST archive, kept only measurements with a quality flag of zero, and averaged them in 10-minute bins. Times are given as BTJD, which is BJD#sub[TDB] − 2457000.

*Gaia.* From DR4 we took the brightness measured on every CCD for the neighbouring stars, and the positions and radial velocities measured on every pass over TOI-4298. The data cover July 2014 to January 2020. We left out the first month, which used a different scanning pattern and is less well calibrated.

*Other observations.* ExoFOP holds a speckle image from the 4.1-m SOAR telescope (1 October 2021, uploaded by C. Ziegler; method in #link(doi("ziegler"))[Ziegler et al. 2020]). It shows no companion within 3″, down to 5.5 mag fainter than the star at 1″ and 7.5 mag at 3.1″. It also holds the results of a spectrum taken with CHIRON on the SMARTS 1.5-m telescope (28 August 2021, uploaded by S. Quinn).

= The star
The TESS Input Catalog #cp("stassun") gives 1.14 $M_dot.o$ and 1.22 $R_dot.o$, without a measured metallicity. Two spectra now show that the star is poor in metals: Gaia's own gives $["Fe/H"] = -0.50$ and the CHIRON spectrum $-0.56$, while the colours measured by Gaia suggest $-0.37$. We adopted $-0.48 plus.minus 0.10$ and fitted the MIST stellar models #cp("dotter", "choi") to the Gaia and 2MASS magnitudes and to the DR4 parallax, corrected for the bias listed with it (8.018 mas). The errors in @star include the typical differences between stellar models, 5% in mass and 4.2% in radius #cp("tayar").

Three checks support the result. The relations between colour and temperature of #ct("casagrande") give $6016 plus.minus 61$ K. Gaia's automatic analysis finds 1.27 $R_dot.o$ and 0.96 $M_dot.o$. And the transits alone, fitted without any information on the star, require a density of #m(V.fit4298.rho_free) g cm#super[−3], against #m(V.star.rho_cgs) g cm#super[−3] from the models. The temperature and gravity that ExoFOP lists for the CHIRON spectrum (5,390 K, $log g = 3.24$) do not fit: such a star would be about six times more luminous than TOI-4298 is.

#figure(placement: none, caption: [The host star. Coordinates, magnitude $G$, RUWE (values near 1 mean that a single-star model fits the positions) and radial velocity are from Gaia DR4, $V$ from the TESS Input Catalog; the rest is from this work.],
  text(8.6pt, table(columns: (1.15fr, 1fr), align: (left, center), tl,
    [Names], [TOI-4298, HD 14989], [TESS Input Catalog], [TIC 146282666], [Gaia DR4 source], [4967249906845494144],
    [RA, Dec (ICRS, epoch 2017.5)], [35.98817°, −34.11000°], [$V$ / $G$ (mag)], [9.64 / 9.53],
    [Distance (pc)], [#m(V.star.distance)], [$T_"eff"$ (K)], [#m(V.star.teff)], [$["Fe/H"]$], [#m(V.star.feh)],
    [Mass ($M_dot.o$)], [#m(V.star.mass)], [Radius ($R_dot.o$)], [#m(V.star.radius)], [Density (g cm#super[−3])], [#m(V.star.rho_cgs)], [$log g$ (cm s#super[−2])], [#m(V.star.logg)], [Luminosity ($L_dot.o$)], [#m(V.star.lum)],
    [Age (Gyr, formal error)], [#m(V.star.age)], [RUWE], [1.05], [Radial velocity (km s#super[−1])], [$-13.1 plus.minus 0.2$], tl))) <star>

= The two signals
We found the 9.995-d signal in a blind search of 5,857 TESS stars, which is described in a separate report in our repository (`paper/survey_report.pdf`). In short, flares were removed, the slow trend was divided out with a biweight filter of 0.75 d #cp("hippke"), and a box least-squares search #cp("kovacs") covered periods of 0.5 to 25 d. The signal has a signal-to-noise ratio (S/N) of 11.8 and a signal detection efficiency (SDE) of 14.6. The search also found TOI-4298.01, at half its true period. When that signal is masked, 9.995 d is the highest peak (@pg; S/N 11.5, SDE 16.4). We call the 9.995-d planet b and the 28.9-d planet c.

We fitted both signals together (@fold) with `batman` #cp("kreidberg") and `emcee` #cp("emcee"). Each transit has its own quadratic baseline, over which the fit is marginalised, so the uncertainty of the trend is part of the errors. We assumed circular orbits, the stellar density of @star as a prior, and limb-darkening coefficients within about 0.1 of those of #ct("claret"). All transit times of planet c were free (@timing_s). The light curve (@lc) covers 13 transits of b and six of c. @fit lists the results.

#figure(placement: auto, scope: "parent", image("../figures/lightcurve_toi4298.pdf", width: 100%), caption: [TESS light curve of TOI-4298 before (upper panels) and after (lower panels) removal of the slow trend, in parts per thousand. Triangles mark the transits. In Sector 107 the last transits of both planets overlap.]) <lc>

#figure(placement: auto, scope: "parent", image("../figures/periodogram_toi4298.pdf", width: 100%), caption: [Periodogram of TOI-4298. *(a)* With planet c masked, the 9.995-d signal is the highest peak; peaks at simple fractions and multiples of its period are marked. *(b)* With planet b masked as well, nothing significant is left. The dashed line shows the level that the highest peak reaches in 1% of scrambled light curves.]) <pg>

#figure(placement: auto, scope: "parent", image("../figures/folded_toi4298.pdf", width: 100%), caption: [Transits of planet b *(a)* and planet c *(b)* with the joint fit. Local baselines and the other planet have been removed. The transits of c are aligned on their individual mid-transit times.]) <fold>

#figure(placement: none, caption: [Results of the joint fit (medians and 68% ranges). The equilibrium temperature assumes zero albedo and full heat redistribution. $Delta chi^2$ is the penalty for leaving the planet out.],
  text(8.6pt, table(columns: (1.35fr, 1fr, 1fr), align: (left, center, center), tl,
    table.header([], [*Planet b*], [*Planet c*]), ml,
    [Period (d)], [#m(V.fit4298.P_b)], [28.896 (mean)], [First mid-transit (BTJD)], [#m(V.fit4298.T_b)], [$1398.406 plus.minus 0.014$],
    ..(([Radius ratio $R_p\/R_star$], "k_#"), ([Depth $(R_p\/R_star)^2$ (ppm)], "depth_#_ppm"), ([Duration (h)], "T14_#_h"), ([Impact parameter], "b_#"), ([$a\/R_star$], "aR_#"), ([Inclination (deg)], "inc_#"), ([*Radius* (#Re)], "Rp_#"), ([Semi-major axis (au)], "a_#_au"), ([Insolation (Earth = 1)], "S_#"), ([Equilibrium temp. (K)], "Teq_#")).map(((lab, k)) => (lab, m(V.fit4298.at(k.replace("#", "b"))), m(V.fit4298.at(k.replace("#", "c"))))).flatten(),
    [Transits observed], [13], [6], [$Delta chi^2$], [#V.fit4298.dchi2_b], [#V.fit4298.dchi2_c], tl))) <fit>

= Are the signals real?
*Planet b.* We shifted the data of each sector by random amounts, which keeps the noise but destroys any repeating signal, and searched again. None of 1,000 such light curves exceeds S/N 8.2, against 11.5 in the real data. In our whole survey we expect $0.5 plus.minus 0.5$ false signals with S/N above 10 and SDE above 12. Sectors 104--107 alone give the same period (9.9923 d, S/N 9.8), and within the uncertainty of that period the older Sectors 3 and 30 contain the signal at $7.4 sigma$, where 1,000 shifted copies reach at most $6.8 sigma$. Odd and even transits agree ($239 plus.minus 20$ and $272 plus.minus 22$ ppm), all 13 transits have the same depth within their errors ($chi^2 = 5.8$ for 12 degrees of freedom), and there is no significant dip half an orbit later (@vet; 1.3 to $1.6 sigma$).

*Planet c.* TESS had already listed this signal. Its six transits have equal depths ($chi^2 = #V.depths_c.chi2$ for 5 degrees of freedom; odd ones #m(V.depths_c.odd) ppm, even ones #m(V.depths_c.even) ppm), and there is no dip half an orbit later (#m(V.depths_c.half) ppm). The joint fit reproduces the durations of both signals with a single stellar density, as expected if both planets orbit the same star.

#figure(placement: auto, scope: "parent", image("../figures/vetting_toi4298.pdf", width: 100%), caption: [Tests of planet b. *(a)* Odd and even transits. *(b)* Flux around orbital phase 0.5, where an eclipsing binary could show a second eclipse. *(c)* Depth in each sector; the band is the average. *(d)* The period found in Sectors 104--107, refined within its error, recovers the transits in Sectors 3 and 30.]) <vet>

= Which star do they come from?
== TESS pixels
We fitted the pixel time series, including the motion of the spacecraft, the background and the transit, and compared the image of the lost light with the TESS point-spread function (@loc). For planet b the dip lies 1.4″ from TOI-4298. The data prefer TOI-4298 to the neighbour by $Delta chi^2 = 6.4$, but 1.8% of artificial transits placed on the neighbour look at least as good. For planet c the dip lies 7.9″ ($2.4 sigma$) from the star, on the side away from the neighbour, with $Delta chi^2 = 17.8$ and 1.0%. The pixels favour the target but cannot exclude the neighbour.

#figure(placement: auto, scope: "parent", image("../figures/localisation_toi4298.pdf", width: 100%), caption: [Where TESS loses the light. *(a, c)* Position of the dip relative to TOI-4298 (cross), with 68%, 95% and 99.7% regions and the neighbour (circle). *(b, d)* Preference for TOI-4298 over the neighbour in artificial transits placed on either star, and in the real data (dashed).]) <loc>

== Gaia brightness of the neighbours <gaia_s>
We calculated each star's share of the light in the TESS apertures, and from it how deep its eclipses would have to be. Eight neighbours within 100″ are bright enough to matter for planet b, and seven for planet c. For the star 6.0″ away the required depths are 7.3% and 12%. Its parallax ($0.38 plus.minus 0.02$ mas, corrected as above) puts it at 2.6 kpc, far behind TOI-4298.

Each Gaia pass gives seven to nine brightness values within 45 seconds; we took their median. Away from the transits the closest neighbour is stable to 0.4%. Gaia measured it nine times during five transits of planet b (@gaia\a). The measured eclipse depth is $-0.06 plus.minus 0.14$%, with a $3 sigma$ upper limit of 0.4%. One of the nine values is 2.5% low on all chips; the next pass, 1.8 h later and still during the same transit, was normal. No single value comes near the required 7.3%.

This result does not depend on predicted transit times. On 6 October 2018 TESS recorded a transit of planet c, and one of planet b followed on 7 October. Gaia passed over the neighbour 16 times in those two days, three times during the first transit and twice during the second (@gaia\b). The neighbour stayed at its normal brightness, so it did not cause these dips.

Gaia's band reaches further into the blue than that of TESS, and an eclipse of a red star could look shallower in it. We tested this with pairs of model stars that together have the colour of the neighbour. In the worst case the eclipses would still be 2.3% (planet b) and 3.9% (planet c) deep for Gaia, against $3 sigma$ limits of 0.4% and 1.2%.

The other possible stars are excluded in the same way (@nb).

#figure(placement: auto, scope: "parent", image("../figures/gaia_neighbours_toi4298.pdf", width: 100%), caption: [Brightness of the star 6.0″ from TOI-4298. *(a)* Gaia measurements (blue) near all predicted transits of planet b, folded on its period, and the eclipse needed if this star caused the dips (orange). *(b)* Two days on which both satellites observed: TOI-4298 with TESS (top; grey 10-minute data, black hourly averages, orange fit) and the neighbour with Gaia (bottom). Error bars show the scatter of the star away from the transits.]) <gaia>

#figure(placement: none, caption: [Gaia measurements of every star that could cause the signals: distance from TOI-4298, magnitude, eclipse depth needed, number of Gaia passes during transits, and measured depth ($1 sigma$ errors), all depths in %. A star that would need more than 100% cannot be the source; for planet c this includes the star at 31.4″.],
  text(7.9pt, table(columns: (auto, auto, auto, auto, auto, auto, auto, auto), align: (right, right, right, right, center, right, right, center), inset: (x: 3.1pt, y: 2.4pt), tl,
    table.header([], [], table.cell(colspan: 3, align: center)[*Planet b*], table.cell(colspan: 3, align: center)[*Planet c*], [*″*], [*G*], [*need*], [*n*], [*measured*], [*need*], [*n*], [*measured*]), ml,
    ..V.gaia.at("4298b").map(r => { let c = V.gaia.at("4298c").find(q => q.at(0) == r.at(0)); ([#r.at(0)], [#r.at(1)], [#r.at(2)], [#r.at(3)], [#r.at(4)], ..(if c == none { ([], [], []) } else { ([#c.at(2)], [#c.at(3)], [#c.at(4)]) })) }).flatten(), tl))) <nb>

== A catalogue entry that is not a star
DR4 lists three further sources within 4″ of TOI-4298. Two are too faint to matter. The third has $G = 15.4$, lies 2.6″ away, and could cause the signals if it were real. It is not. Gaia matched it on only 5 passes, against 179 for the true neighbour. Its measured positions scatter by 150 mas, about 250 times the measuring error, and in three of the five cases they coincide with TOI-4298 itself along the scan direction. The SOAR image would show a star this bright at 2.6″ and does not. Such entries come from the diffraction spikes of bright stars.

== Would the test have noticed an eclipse?
We repeated the test on eight eclipsing binaries that our survey had found and that TESS observed over several years. Gaia sees all eight fade at the times that TESS predicts, by 3.5% to 54%. The smallest drop is a $3 sigma$ measurement in a star that also varies between eclipses; the others are clear.

= Unseen companion stars
A planet could also orbit a faint companion star too close to TOI-4298 to be seen. Gaia limits this in two ways. Its 190 position measurements over 5.2 years follow a straight path, apart from parallax, with accelerations of $-0.002 plus.minus 0.005$ and $0.003 plus.minus 0.007$ mas yr#super[−2]. Its 46 radial velocities are constant ($chi^2 = 41.6$ for 45 degrees of freedom), and the semi-amplitude at the period of planet b is $79 plus.minus 124$ m s#super[−1], which excludes a stellar companion on that orbit.

We simulated 300,000 companions with the binary statistics that TRICERATOPS uses #cp("moe") and weighted each by how well it agrees with the positions, the velocities and the SOAR image (@comp). The image alone leaves #V.companions.at("SOAR and catalogue only")% of them. With Gaia #V.companions.all% remain, mostly faint stars of 0.1 to 0.2 $M_dot.o$ at 50 to 300 au. As a check, we analysed five stars for which DR4 lists a measured acceleration. For four our values agree with the catalogue; for the fifth, whose acceleration changes strongly with time, the agreement is only rough.

#figure(placement: auto, scope: "parent", image("../figures/companions_toi4298.pdf", width: 100%), caption: [Unseen companion stars of TOI-4298 that are still possible *(a)* with the SOAR image alone and *(b)* when the Gaia positions and velocities are added, as a function of separation and mass ratio.]) <comp>

= False-positive probability
TRICERATOPS #cp("giacalone") compares a planet with every kind of eclipsing binary on the target, on unseen companions and on nearby stars. A planet is usually called validated if the total false-positive probability (FPP) is below 1.5% and the part from nearby stars (NFPP) below 0.1%. Without Gaia, the FPP is about 0.7% for both planets, but the NFPP is 0.09% for planet b and 0.6% for planet c. Because of the neighbours, planet c fails and planet b sits right on the limit.

We ran it again with the companions that remain in @comp, and multiplied the probability of each nearby star by the likelihood ratio of its Gaia measurements. The FPP is now #m(V.fpp_gaia.at("4298b").FPP) for planet b and #m(V.fpp_gaia.at("4298c").FPP) for planet c, and the NFPP is negligible. With coarser bins, or with a light curve from a fit without the stellar density, the FPP of planet b stays below $10^(-4)$.

#ct("giacalone") warn that the FPP alone is not reliable for signals with an S/N below 15, which includes ours. We therefore rest the case on the direct evidence: the neighbours did not fade, and Gaia sees no companion. A hidden background star is unlikely as well, because TOI-4298 lies far from the plane of the Milky Way (Galactic latitude $-69 degree$), where faint stars are sparse; this case is part of the FPP. We conclude that both signals are planets of TOI-4298. Systems with several transiting candidates also contain few false positives #cp("lissauer"), which we did not include in the numbers.

= The timing of planet c <timing_s>
== Transits that drift by hours
A constant period does not fit the six transits of planet c (@timing; $chi^2 = #V.timing.chi2$ for 4 degrees of freedom). ExoFOP user _basayodelcastillo_ showed this on 2 December 2026, and we confirm it. If the recent transits keep a constant period, either the Sector 30 transit came #V.timing.S30_h h too early or the Sector 3 transit #V.timing.S3_h h too late. The data cannot tell which.

Planets pull on each other and shift their transits #cp("agol", "lithwick"). We integrated the orbits with REBOUND #cp("rein"), with planet masses of 5.4 and 8.4 Earth masses estimated from the radii #cp("chen"). Planet b shifts the transits of c by only about two minutes. If the drift is real, another body must cause it.

#figure(placement: auto, scope: "parent", image("../figures/timing_toi4298.pdf", width: 100%), caption: [The six transits of planet c against the best constant period, 28.8964 d (dashed lines). Black points are 1-hour averages, orange curves the joint fit. Numbers give the measured minus the predicted time.]) <timing>

== Two unexplained dips
The light curve contains two isolated dips that neither planet explains, at BTJD 2116.48 (Sector 30) and 4236.90 (Sector 106; marked in @lc). The tess-hunt project had noted the second one. Both last about 8 h and have the same depth, $328 plus.minus 65$ and $329 plus.minus 57$ ppm. The strongest dip of this length anywhere else in the data, outside the known transits, reaches $4.1 sigma$, against 5.0 and $5.8 sigma$. None of 45 and 110 nearby stars dips at the same moments.

There is a reason for caution. The dips lie 0.6 d and 1.4 d after the start of a sector, where instrumental trends are most common. In the pixel data the second dip appears at the position of TOI-4298; for the first one the pixels are too noisy to tell.

If both dips came from one planet, its radius would be about 2.4 #Re and its period 2120.42 d divided by a whole number. Most periods below 57 d are excluded, because TESS would have seen further transits. One of the shortest that remain, 57.31 d, is close to twice the period of planet c (ratio 1.98), where the pull between planets builds up. In our simulations a third planet of 6.5 Earth masses in this orbit moves the transits of c by hours. With eccentricities of up to 0.05 to 0.1 it reproduces the size of the observed drift in 12 to 32% of the simulated systems. At 58.9 d this happens in at most 2%, at 62 d and 76 d never.

This is a possibility and not a detection, since two dips do not fix a period. It can be tested: at 57.31 d the planet would transit near 16 October 2027, uncertain by several hours, when ESA's CHEOPS telescope can observe the star.

= Discussion
Both planets lie above the gap near 1.8 #Re that separates rocky planets from those with thick gas envelopes #cp("fulton"). Planet b receives about 240 times and planet c about 59 times the light that Earth gets from the Sun. With the masses estimated above, the star would move by about 1.7 and 1.9 m s#super[−1]. That is within reach of the best spectrographs for a star this bright.

Small planets occur around stars with a wide range of metallicities #cp("buchhave"). TOI-4298, with about a third of the Sun's iron and an age near 10 Gyr, is at the metal-poor and old end of the stars known to host them.

TESS is not scheduled to observe the star again before September 2028. CHEOPS can see it from late August to late November and could record single transits of either planet. More transit times of planet c would be the most useful next step.

= Limits of this work
- The planets are validated statistically. Their masses have not been measured.
- We made no new observations. The SOAR image and the CHIRON spectrum were taken by others and used as published on ExoFOP.
- The planet radii scale with the radius of the star, which carries an error of 4.4%.
- Our check of earlier claims covers public sources up to 25 December 2026.
- No independent expert has checked the analysis or the code yet.

= Code, data and statement on the use of AI
The code, the result tables, the figures and the source of this paper are public at #link("https://github.com/Dragon-Folly/tess-inner-candidates")[github.com/Dragon-Folly/tess-inner-candidates], with scripts that download the public input data.

The author set the goal of the project, the required steps of the search and the vetting, and the focus of this paper. An AI model (Claude Opus 5.6, Anthropic) chose the detailed methods, wrote and ran the code, made the figures and drafted the text. The author has not yet completed a check of every step. This version is a draft and should be read as one.

*Acknowledgements.* This work uses data from the TESS mission, funded by NASA's Science Mission Directorate and obtained from the Mikulski Archive for Space Telescopes; from the ESA mission Gaia (#link("https://www.cosmos.esa.int/gaia")[cosmos.esa.int/gaia]), processed by the Gaia Data Processing and Analysis Consortium (DPAC); from the Exoplanet Follow-up Observation Program website (#link("https://doi.org/10.26134/ExoFOP5")[doi:10.26134/ExoFOP5]), operated by Caltech under contract with NASA; and from the Two Micron All Sky Survey. We thank the observers who made their SOAR and CHIRON data public, and the authors of the earlier public analyses named in the introduction. Software: NumPy, SciPy, Numba, Astropy #cp("astropy"), Matplotlib, wotan, batman, emcee, TRICERATOPS, REBOUND and Typst.

#heading(numbering: none)[References]
#{
  set text(8.2pt); set par(hanging-indent: 1em, justify: false, spacing: 0.5em)
  for (k, r) in refs.pairs().filter(p => p.at(0) in used).sorted(key: p => p.at(1).at(0) + p.at(1).at(1)) [#r.at(2). #link("https://doi.org/" + r.at(3))[doi:#r.at(3)] #parbreak()]
}
