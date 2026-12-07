# Part A. Advanced method: contrails (set 3)

Draft 3 (2026-12-07), 52 weekly flights, shortened for 2 pages with Table 1 and
the altitude figure. Numbers from Results_Advanced/ and report/tables.md.

## A1. Choice and set-up

With the basic method, contrails make up 83 % of the airline's climate impact
(188 kt CO2eq per year). Yet the pre-computed files ignore the particle number
emitted, so they cannot tell BAU from SAF, and Dr Eastham confirmed that they
sit at a low altitude for a G650ER. I therefore ran the contrail model myself.

I used CoCiP (Schumann, 2012) in pycontrails 0.66.1, driven by hourly ERA5
reanalysis at 0.25° (Hersbach et al., 2020) on 150-300 hPa over 20-85°N,
140°W-60°E, from departure to 20 h after arrival (the maximum contrail age in
CoCiP). Each flight follows the great circle of the LONG files and leaves LAX at
01:00 UTC, as in those files; Dr Eastham accepted this choice if explained. The
aircraft takes its set-1 fuel flow, overall efficiency and nvPM number index
(1.38e15 per kg of fuel); SAF halves this index.

I simulated 52 flights, one every seven days of 2019, which covers every season.
A full year was out of reach: the meteorology of one flight means 20 GB to read
from the ARCO-ERA5 copy, and Copernicus requests waited 8 to 12 hours each. Each
flight ran at five constant levels, from 250 hPa (FL340) to 163.7 hPa (FL428, the
set-1 cruise level), for BAU and SAF, with the humidity correction of Teoh et
al. (2022) as reference and without it as a low case. The mean energy forcing
(EF) per flight, times 730 flights, gives the annual EF, converted to CO2eq as in
the basic method.

## A2. Validation

Before trusting a result close to zero, I checked that my set-up reproduces the
course files. At 250 hPa my EF follows them flight by flight (r = 0.91 over the
52 flights), which suggests the files were run close to that level. In
magnitude it reaches 36 % of theirs: the files come from an undocumented
reference aircraft, with its own fuel burn, soot emissions and wingspan, so I
rely on the correlation, not on the totals.

Two checks mattered. CoCiP reads the meteorology a few hundred metres below the
flight level for the wake-vortex sinking; with a grid ending at 250 hPa, a
flight at 245 hPa lost every contrail without any warning, so I extended the
grid to 300 hPa. The ARCO-ERA5 copy also matches the Copernicus files
(temperature within 3e-4 K).

## A3. Result: contrails against cruise altitude

Table 1 and Figure X follow the same 52 flights from FL340 to FL428. Persistent
contrails form on 52 flights at FL340, 51 at FL362, 39 at FL387 and 19 at
FL409. At FL428 a single flight keeps one: on 3 December it lives 25 minutes
over 30 km and cools slightly. The contrail impact at the G650ER cruise level is
therefore about zero, and one event in 52 bounds the share of flights with
persistent contrails below 8.8 % at 95 % confidence.

Contrails do form on every flight at FL428: the Schmidt-Appleman criterion
holds over up to 8 200 km. They cannot persist, because the route runs above
the tropopause in dry stratospheric air (median relative humidity over ice of
0.02 to 0.10 on the flights I diagnosed), and the crystals sublimate within
minutes. Two kilometres lower, the route crosses ice-supersaturated layers on
almost every flight.

## A4. Uncertainty

Cruise altitude dominates: from FL428 to FL362 the annual contrail impact rises
from about 0 to 53 kt CO2eq. The rest matters less.

- Sample: 52 flights bound the frequency at FL428 to 8.8 %, not to zero.
- Humidity: without correction, the EF at FL362 falls by a factor of 2.6. ERA5
  underestimates ice supersaturation, so I treat this case as a lower bound;
  Table 1 shows both.
- Flight profile: I model a constant cruise level, without the climb and descent
  through lower, moister air.
- Efficacy: triangular law (0.21, 0.42, 0.63) around Lee et al. (2021).

A Monte Carlo of 10 000 draws combines a bootstrap of the flights, the humidity
case (one draw in two) and the efficacy. At FL362, BAU contrails reach 31 kt
CO2eq per year [13-71, 5-95 %] and SAF avoids 12 kt [5-29]. At FL428 the whole
5-95 % range stays within 0.2 t of zero.

## A5. Comparison with the basic method

The basic method gives 188 kt CO2eq of contrails and 70.1 M USD of damages per
year; the advanced method gives about 0 kt and 27.5 M USD, two thirds of which
come from air quality. It also captures what the basic method cannot: when
contrails exist, halving the particle number cuts their impact by about 40 %
(Table 1). For this airline, the cruise level decides the contrail term far more
than the fuel does; Part B draws the consequences for SAF.

## References to check

- Schumann, U. (2012). A contrail cirrus prediction model. Geosci. Model Dev.
- Hersbach, H. et al. (2020). The ERA5 global reanalysis. Q. J. R. Meteorol. Soc.
- Teoh, R. et al. (2022). Aviation contrail climate effects in the North Atlantic
  from 2016 to 2021. Atmos. Chem. Phys. (humidity correction; the latitude
  extension used by pycontrails is not peer-reviewed yet)
- Lee, D. S. et al. (2021). The contribution of global aviation to anthropogenic
  climate forcing for 2000 to 2018. Atmos. Environ.
- Carver, R. W. et al. (2023). ARCO-ERA5: an analysis-ready cloud-optimized
  reanalysis dataset. (Google Research; check the exact reference)
- pycontrails 0.66.1 (Shapiro et al., Zenodo)
