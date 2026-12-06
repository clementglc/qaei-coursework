# Part A. Advanced method: contrails (set 3)

Draft 1 (2026-12-06). Numbers from Results_Advanced/ and report/tables.md.
Update N = 28 and the 10.1 % bound once the weekly flights are in.

## A1. Choice and set-up

With the basic method, contrails account for 188 kt CO2eq per year, 83 % of the
airline's climate impact. The pre-computed files cannot tell BAU from SAF, since
they do not respond to the particle number emitted. I chose set 3 for the
advanced method and ran the contrail model myself.

I used CoCiP (Schumann, 2012) through pycontrails 0.66.1, driven by ERA5 hourly
reanalysis at 0.25° (Hersbach et al., 2020) over a regional domain (20-85°N,
140°W-60°E) that contains the route and the contrail drift. Each flight follows
the great circle of the LONG files and leaves LAX at 01:00 UTC, the time used in
those files (the brief gives 09:00 UTC; Dr Eastham accepted either choice). The
flight uses the set-1 performance of the G650ER: fuel flow from the Breguet
cruise, overall efficiency, and the set-1 nvPM number index of the BR725
(1.38e15 per kg of fuel). For SAF, I halve this index. I ran each case
with the ERA5 humidity correction of Teoh et al. (2022), as the reference, and
without it, as the low case.

The reference sample holds 28 flights at the set-1 cruise level (163.7 hPa,
FL428 in ISA): the 15th and the 16th of every month and one flight per week.
I scale the mean energy forcing (EF) per kilometre to the route length and to
730 flights per year, then convert it to CO2eq as in the basic method (efficacy
0.42, AGWP100 of CO2).

## A2. Validation against the course data

Before trusting a result of zero, I checked that my set-up reproduces the
pre-computed files at the altitude they were run. Dr Eastham confirmed that this
altitude is low for a G650ER. At 250 hPa (FL340), my EF follows the files day by
day (r = 0.96 over the twelve 15th of 2019) and reaches 42 % of their total.
At 225 hPa the correlation drops to 0.80 and the ratio to 27 %. The ranking of
the days, which depends on the weather, matches; the remaining gap in magnitude
comes from the altitude and from aircraft assumptions I cannot see in the files.

Two pitfalls showed up on the way. CoCiP reads the meteorology a few hundred
metres below the flight level to compute the wake-vortex sinking. With a grid
that stops at 250 hPa, a flight at 245 hPa lost every contrail and returned
EF = 0 with no warning. I extended the grid to 300 hPa for the low levels.
I also checked that dropping two optional fields (geopotential and cloud cover)
changes the EF by less than 0.1 %, which let me download the weekly flights
faster.

## A3. Main result: contrails against cruise altitude

Table 1 and Figure X run the same twelve flights from FL340 to FL428. At FL340
and FL362 every flight forms persistent contrails. At FL409, five flights out of
twelve still do. At FL428, none does, and the contrail impact falls to zero.
Over the full sample of 28 flights at FL428, no contrail lives longer than one
30-minute time step. With zero events in 28 trials, the share of flights with
persistent contrails stays below 10 % at 95 % confidence.

Contrails do form on each flight (Schmidt-Appleman criterion met over 1 600
to 9 500 km), but they need ice-supersaturated air to persist. At FL428 the route runs above the tropopause,
in stratospheric air with a median relative humidity over ice of 0.02 to 0.10.
The ice crystals sublimate within minutes. A flight 2 km lower crosses
supersaturated layers on every day of the sample.

## A4. Uncertainty

The cruise altitude dominates the uncertainty: between FL428 and FL362 the
annual contrail impact goes from 0 to 78 kt CO2eq. The other sources matter
less.

- Sample size: 28 flights bound the frequency of persistent contrails to
  10 %, not to zero.
- Humidity correction: without it, the EF at FL362 drops by a factor of 2.6.
- Constant altitude: I do not model the climb and descent, where the aircraft
  crosses lower and moister levels.
- Efficacy of contrail forcing: I sample it from a triangular law
  (0.21, 0.42, 0.63) around the value of Lee et al. (2021).

A Monte Carlo of 10 000 draws combines the bootstrap of the flights, the humidity
correction (one case in two) and the efficacy. At FL362, BAU contrails reach
45.6 kt CO2eq per year [18.9-110.1, 5-95 %] and SAF avoids 17.6 kt
[7.2-43.0]. At FL428 every draw gives zero.

## A5. Comparison with the basic method

The basic method gives 188 kt CO2eq per year of contrails and total damages of
70.1 M USD per year. The advanced method gives 0 kt at the G650ER cruise level
and 27.5 M USD per year, with air quality as 68 % of the damages. It also shows
the effect of SAF on contrails, which the basic method cannot: when contrails
exist, halving the particle number cuts their impact by 35 to 45 % (Table 1).
For this airline, the cruise level decides the contrail term; the fuel changes
it by less than half.

## References to check

- Schumann, U. (2012). A contrail cirrus prediction model. Geosci. Model Dev.
- Hersbach, H. et al. (2020). The ERA5 global reanalysis. Q. J. R. Meteorol. Soc.
- Teoh, R. et al. (2022). Aviation contrail climate effects in the North Atlantic
  from 2016 to 2021. Atmos. Chem. Phys. (humidity correction; the latitude
  extension used by pycontrails is not peer-reviewed yet)
- Lee, D. S. et al. (2021). The contribution of global aviation to anthropogenic
  climate forcing for 2000 to 2018. Atmos. Environ.
- pycontrails 0.66.1 (Shapiro et al., Zenodo)
