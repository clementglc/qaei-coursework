# Report tables (values from Results_Advanced/numerical.dat, run of 2026-12-07)

Sample: 52 flights LAX -> JMK, one every 7 days of 2019 (1 Jan + 7k days), CoCiP
run at each level below for BAU and SAF, with and without humidity scaling.

## Table 1. Contrails against cruise altitude (CoCiP, 52 weekly flights of 2019)

| Cruise level | Flights with persistent contrails | Contrail CO2eq, BAU [kt/yr] | SAF [kt/yr] | SAF change | EF / LONG files (r) |
|---|---|---|---|---|---|
| FL340 (250 hPa) | 52/52 | 71.9 [27.6] | 42.9 [16.0] | -40 % [-42 %] | 0.36 (0.91) |
| FL362 (225 hPa) | 51/52 | 53.1 [20.0] | 31.8 [12.6] | -40 % [-37 %] | 0.26 (0.59) |
| FL387 (200 hPa) | 39/52 | 23.9 [9.7] | 14.2 [6.1] | -40 % [-38 %] | 0.12 (0.25) |
| FL409 (180 hPa) | 19/52 | 9.6 [4.5] | 6.0 [3.1] | -37 % [-32 %] | 0.05 (0.32) |
| FL428 (163.7 hPa, G650ER) | 1/52 (bound 8.8 %) | ≈ 0 (-0.0001) [0] | ≈ 0 [0] | n/a | ≈ 0 |
| Basic method (LONG files) | 364/365 (EF != 0) | 188.5 | 188.5 | 0 % | 1 |

Reference humidity scaling (Teoh et al. 2022) first, no scaling in brackets. No
scaling underestimates ice supersaturation in ERA5, so the bracketed values act
as a lower bound. FL from ISA; bound = 95 % upper bound on the share of flights.
The FL428 contrail has EF -2.2e10 J, against 9.3e14 J per flight in the LONG files.

## Table 2. Summary of results per year, basic and advanced methods, BAU and SAF

| | Basic, BAU | Basic, SAF | Advanced, BAU | Advanced, SAF |
|---|---|---|---|---|
| Cruise fuel [t] / NOx [t NO2] | 11 532 / 90.1 | 11 532 / 85.6 | 11 532 / 90.1 | 11 532 / 85.6 |
| Deaths per year (O3 + PM2.5) | 1.09 | 1.04 | 1.09 | 1.04 |
| Climate, contrails [kt CO2eq] | 188.5 | 188.5 | ≈ 0 | ≈ 0 |
| Climate, total [kt CO2eq] | 228.0 | 227.9 | 39.6 | 39.4 |
| Damages [M USD2024] | 70.10 | 69.13 | 27.50 | 26.54 |
| Fuel cost [M USD2024] | 8.98 | 17.95 | 8.98 | 17.95 |
| SAF net balance [M USD2024] | | -8.01 | | -8.01 |
| Damages per passenger [USD] | 8 423 | 8 307 | 3 305 | 3 189 |

## Table 3. Annual impacts, BAU vs SAF (advanced method, contrails at FL428)

| | BAU | SAF | SAF - BAU |
|---|---|---|---|
| Cruise fuel [t] | 11 532 | 11 532 | 0 |
| NOx [t NO2] | 90.1 | 85.6 | -4.5 |
| nvPM number | 1.59e22 | 7.93e21 | -50 % |
| Deaths per year, O3 / PM2.5 | 0.541 / 0.549 | 0.514 / 0.522 | -0.054 |
| Climate CO2 [t CO2eq] | 36 442 | 36 442 | 0 |
| Climate NOx [t CO2eq] | 3 128 | 2 971 | -156 |
| Climate contrails [t CO2eq] | ≈ 0 | ≈ 0 | ≈ 0 |
| Damages, climate CO2 [M USD2024] | 8.24 | 8.24 | 0 |
| Damages, climate NOx | 0.71 | 0.67 | -0.04 |
| Damages, air quality O3 | 9.21 | 8.75 | -0.46 |
| Damages, air quality PM2.5 | 9.35 | 8.89 | -0.47 |
| Total damages | 27.50 | 26.54 | -0.96 |
| Fuel cost | 8.98 | 17.95 | +8.98 |
| Damages per passenger [USD] | 3 305 | 3 189 | -116 |

## Table 4. SAF net balance in three terms [M USD2024/yr] (> 0: SAF worth it)

The specification gives SAF no CO2 benefit (same combustion CO2, no life-cycle
credit): the reference balance follows it, the 50 % and 80 % life-cycle credits
are a sensitivity.

| Term | FL428 (reference) | FL362 (sensitivity) |
|---|---|---|
| Fuel surcharge | -8.98 | -8.98 |
| NOx, O3 and PM2.5 damages avoided | +0.96 | +0.96 |
| Contrail damages avoided | ≈ 0 | +4.80 |
| **Balance, specification (no life-cycle credit)** | **-8.01** | **-3.21** |
| Life-cycle CO2 damages avoided, 50 % / 80 % | +4.12 / +6.59 | +4.12 / +6.59 |
| Balance with 50 % / 80 % life-cycle credit | -3.89 / -1.42 | +0.91 / +3.38 |

Basic method vs advanced (BAU): total damages 70.10 vs 27.50 M USD/yr; contrails
188 455 vs ≈ 0 t CO2eq/yr (83 % vs 0 % of the climate impact).

## Monte Carlo at FL362 (225 hPa), t CO2eq/yr, median [5-95 %], 10 000 draws

BAU 31 158 [12 818-71 376]; SAF 19 127 [8 089-42 723]; avoided 11 910 [4 650-28 807].
At FL428 the 5-95 % range is -0.2 to 0 t.
