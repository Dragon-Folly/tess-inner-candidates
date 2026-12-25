#!/usr/bin/env bash
# Exact commands behind the tests of the two stars. Run from the repository root; steps are independent unless noted.
# Steps marked [pixels] need the target pixel files (first two lines); steps marked [tri] need a second environment with TRICERATOPS 1.1.0.
set -e
PY=".venv/bin/python -W ignore"; S=data/catalogs/toihost_sample.csv; LC=data/lc_short; mkdir -p results/log
A="63698669"; Ab="9.550597:1363.10218:0.139"; Ak="29.3505:3202.52:0.25,3000:1364.6:0.25"
B="146282666"; Bb="9.9950089:1389.334:0.204"; Bk="28.8963:1398.33255:0.42"

$PY scripts/00_sector_index.py; $PY scripts/16_get_tpf.py $A 2 29 69 96 106 107; $PY scripts/16_get_tpf.py $B 3 30 104 105 106 107      # about 1 GB

# joint transit fits (with and without the prior on the stellar density) and transit times
for k in "1892 prior" "1892 free" "4298 prior" "4298 free"; do $PY scripts/30_joint_fit.py $k 6000; done
$PY scripts/43_transit_times.py 1892; $PY scripts/43_transit_times.py 4298

# false alarms: scrambled light curves, hold-out test, transits near gaps, phase 0.5
$PY scripts/29_star_null_fgk.py $A 2000 6 $Ak $Ab keep $S $LC; $PY scripts/29_star_null_fgk.py $A 2000 6 $Ak $Ab mask $S $LC; $PY scripts/29_star_null_fgk.py $B 1000 6 $Bk $Bb keep $S $LC
$PY scripts/33_holdout.py $A "$Ak,3000:4269.36:0.2" "2 29 69 96" "106 107"; $PY scripts/33_holdout.py $B "$Bk" "3 30" "104 105 106 107"
$PY scripts/46_edges.py 1892; $PY scripts/46_edges.py 4298; $PY scripts/37_secondary.py 1892; $PY scripts/37_secondary.py 4298

# sensitivity: 1,800 injected planets
$PY scripts/34_injection.py $A "$Ak,$Ab" 1800 6 0.7953 2.663 0.7 3.5

# [pixels] position of the dip on the sky, for all sectors together and sector by sector
$PY scripts/28_localise2.py $A 9.550597 1363.10218 0.139 "2 29 69 96 106 107" "29.3505:3202.52:0.21,3000:1364.6:0.2,3000:4269.36:0.2" inj
$PY scripts/28_localise2.py $B 9.9950089 1389.334 0.204 "3 30 104 105 106 107" "28.8963:1398.33255:0.33" inj
$PY scripts/45_localise_sectors.py $A 9.550588 1363.1032 0.1433 "2 29 69 96 106 107" "29.35133:3202.5129:0.211,2000:1364.63:0.24"
$PY scripts/45_localise_sectors.py $B 9.995005 1389.3317 0.2079 "3 30 104 105 106 107" "28.8956:1398.404:0.296,2000:2116.48:0.3,2000:4236.90:0.3,2000:2120.669:0.3"

# [tri] false-positive probabilities
$PY scripts/31_soar_curves.py; $PY scripts/32a_fpp_input.py 1892; $PY scripts/32a_fpp_input.py 4298
echo "then, in the TRICERATOPS environment (arguments: star, signal, number of runs, first random seed): scripts/32b_fpp_run.py 1892 b 5 100; 1892 b 5 400 nocc; 1892 c 5 200; 4298 b 5 300"

$PY scripts/41_next_transits.py; $PY scripts/42_paper_values.py; $PY scripts/40_figures.py
