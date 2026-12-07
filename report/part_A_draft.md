# Part A. Advanced method: contrails (set 3)

Draft 2 (2026-12-07), 52 weekly flights. Numbers from Results_Advanced/ and
report/tables.md.

## A1. Choice and set-up

With the basic method, contrails account for 188 kt CO2eq per year, 83 % of the
airline's climate impact. The pre-computed files cannot tell BAU from SAF, since
they do not respond to the particle number emitted, and Dr Eastham confirmed
that they sit at a low altitude for a G650ER. I chose set 3 for the advanced
method and ran the contrail model myself.

I used CoCiP (Schumann, 2012) through pycontrails 0.66.1, driven by ERA5 hourly
reanalysis at 0.25° (Hersbach et al., 2020) on 150-300 hPa over a regional
domain (20-85°N, 140°W-60°E) that contains the route and the contrail drift.
The meteorology covers each flight and the 20 h after arrival, the maximum
contrail age in CoCiP. Each flight follows the great circle of the LONG files
and leaves LAX at 01:00 UTC, the time used in those files (the brief gives
09:00 UTC; Dr Eastham accepted either choice if explained). The flight uses the
set-1 performance of the G650ER: fuel flow from the Breguet cruise, overall
efficiency, and the set-1 nvPM number index of the BR725 (1.38e15 per kg of
fuel). For SAF, I halve this index.

The sample holds 52 flights, one every seven days of 2019, which covers every
season. I could not run all 365 days: the meteorology of one flight means about
20 GB to read from the ARCO-ERA5 copy (13 minutes), and requests to the
Copernicus data store waited 8 to 12 hours each. I ran every flight at five
constant cruise levels, from 250 hPa (FL340) to 163.7 hPa (FL428, the set-1
cruise level in ISA), for BAU and SAF, with the ERA5 humidity correction of
Teoh et al. (2022) as the reference and without it as a low case. I take the
mean energy forcing (EF) per flight over the sample, multiply it by 730 flights
per year and convert it to CO2eq as in the basic method (efficacy 0.42, AGWP100
of CO2).

## A2. Validation against the course data

Before trusting a result close to zero, I checked that my set-up reproduces the
pre-computed files at a lower level. At 250 hPa (FL340), my EF follows the files
flight by flight (r = 0.91 over the 52 flights). This suggests the files were
run close to that level. The validation rests on this correlation, which
reflects the weather of each day. In magnitude my EF reaches 36 % of theirs;
the files come from another reference aircraft, whose fuel burn, soot emissions
and wingspan they do not document, so I did not expect the totals to match.
At 225 hPa the correlation drops to 0.59, and higher up the two series no
longer follow each other.

Two pitfalls showed up on the way. CoCiP reads the meteorology a few hundred
metres below the flight level to compute the wake-vortex sinking. With a grid
that stops at 250 hPa, a flight at 245 hPa lost every contrail and returned
EF = 0 with no warning. I extended the grid to 300 hPa. I also checked that the
ARCO-ERA5 copy matches the Copernicus files (temperature within 3e-4 K) and that
dropping two optional fields (geopotential and cloud cover) changes the EF by
less than 0.1 %.

## A3. Main result: contrails against cruise altitude

Table 1 and Figure X run the same 52 flights from FL340 to FL428. At FL340 every
flight forms persistent contrails, and 51 of 52 still do at FL362. The count
falls to 39 at FL387 and 19 at FL409. At FL428, one flight out of 52 keeps a
contrail beyond the first time step: on 3 December it lives 25 minutes over
30 km and cools slightly. The annual contrail impact at the G650ER cruise level
is therefore about zero. With one event in 52 trials, the share of flights with
persistent contrails stays below 8.8 % at 95 % confidence.

Contrails do form on every flight at FL428 (Schmidt-Appleman criterion met over
up to 8 200 km), but they need ice-supersaturated air to persist. At FL428 the
route runs above the tropopause, in stratospheric air with a median relative
humidity over ice of 0.02 to 0.10, and the ice crystals sublimate within
minutes. Two kilometres lower, the route crosses supersaturated layers on almost
every flight.

## A4. Uncertainty

The cruise altitude dominates the uncertainty: between FL428 and FL362 the
annual contrail impact goes from about 0 to 53 kt CO2eq. The other sources
matter less.

- Sample size: 52 flights bound the frequency of persistent contrails at FL428
  to 8.8 %, not to zero.
- Humidity correction: without it, the EF at FL362 drops by a factor of 2.6.
  ERA5 underestimates ice supersaturation, so I read the uncorrected case as a
  lower bound rather than an equally likely one; Table 1 gives both.
- Constant altitude: I do not model the climb and descent, where the aircraft
  crosses lower and moister levels.
- Efficacy of contrail forcing: I sample it from a triangular law
  (0.21, 0.42, 0.63) around the value of Lee et al. (2021).

A Monte Carlo of 10 000 draws combines the bootstrap of the flights, the humidity
correction (one case in two) and the efficacy. At FL362, BAU contrails reach
31 kt CO2eq per year [13-71, 5-95 %] and SAF avoids 12 kt [5-29]. At FL428 the
whole 5-95 % range lies within 0.2 t of zero.

## A5. Comparison with the basic method

The basic method gives 188 kt CO2eq per year of contrails and total damages of
70.1 M USD per year. The advanced method gives about 0 kt at the G650ER cruise
level and 27.5 M USD per year, with air quality as 68 % of the damages. It also
shows the effect of SAF on contrails, which the basic method cannot: when
contrails exist, halving the particle number cuts their impact by about 40 %
(Table 1).

For this airline, the cruise level decides the contrail term. At FL428 the SAF
balance has three terms (Table 3): a fuel surcharge of 8.98 M USD per year,
0.96 M USD of NOx and air-quality damages avoided, and about nothing from
contrails, so SAF loses 8.0 M USD per year under the specification, which gives
SAF no life-cycle CO2 credit. A 50 % or 80 % life-cycle credit avoids a further
4.1 or 6.6 M USD and narrows the loss to 3.9 or 1.4 M USD. If the aircraft
cruised at FL362 instead, SAF would also avoid 4.8 M USD of contrail damages,
and with a 50 % life-cycle credit the balance would turn positive (+0.9 M USD).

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
