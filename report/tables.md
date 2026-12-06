# Report tables (values from Results_Advanced/numerical.dat, run of 2026-12-06)

Update the sample size (N = 28) and the 95 % bound (10.1 %) after the last weekly
flights arrive (python main.py data).

## Table 1. Contrails against cruise altitude (CoCiP, 15th of each month 2019, 12 flights)

| Cruise level | Flights with persistent contrails | Contrail CO2eq, BAU [kt/yr] | SAF [kt/yr] | SAF change | EF / LONG files (r) |
|---|---|---|---|---|---|
| FL340 (250 hPa) | 12/12 | 123.7 [50.9] | 74.1 [31.0] | -40 % | 0.42 (0.96) |
| FL362 (225 hPa) | 12/12 | 78.5 [30.5] | 48.0 [18.9] | -39 % | 0.27 (0.80) |
| FL387 (200 hPa) | 11/12 | 37.0 [20.7] | 20.3 [11.9] | -45 % | 0.13 (0.69) |
| FL409 (180 hPa) | 5/12 | 10.6 [4.9] | 6.9 [3.2] | -35 % | 0.04 |
| FL428 (163.7 hPa, G650ER) | 0/12 (0/28 over the full sample) | 0 | 0 | n/a | 0 |
| Basic method (LONG files) | 364/365 flights with EF != 0 | 188.5 | 188.5 | 0 % | 1 |

Values in brackets: no humidity scaling. FL from ISA.

## Table 2. Annual impacts, BAU vs SAF (advanced method, contrails at FL428)

| | BAU | SAF | SAF - BAU |
|---|---|---|---|
| Cruise fuel [t] | 11 532 | 11 532 | 0 |
| NOx [t NO2] | 90.1 | 85.6 | -4.5 |
| nvPM number | 1.59e22 | 7.93e21 | -50 % |
| Deaths per year, O3 / PM2.5 | 0.541 / 0.549 | 0.514 / 0.522 | -0.054 |
| Climate CO2 [t CO2eq] | 36 442 | 36 442 | 0 |
| Climate NOx [t CO2eq] | 3 128 | 2 971 | -156 |
| Climate contrails [t CO2eq] | 0 | 0 | 0 |
| Damages, climate CO2 [M USD2024] | 8.24 | 8.24 | 0 |
| Damages, climate NOx | 0.71 | 0.67 | -0.04 |
| Damages, air quality O3 | 9.21 | 8.75 | -0.46 |
| Damages, air quality PM2.5 | 9.35 | 8.89 | -0.47 |
| Total damages | 27.50 | 26.54 | -0.96 |
| Fuel cost | 8.98 | 17.95 | +8.98 |
| Damages per passenger [USD] | 3 305 | 3 189 | -116 |

## Table 3. SAF net balance [M USD2024/yr] (> 0: SAF worth it)

| Life-cycle CO2 reduction of SAF | Contrails at FL428 (reference) | Contrails at FL362 (sensitivity) | Basic method (LONG files) |
|---|---|---|---|
| 0 % (specification) | -8.01 | -1.12 | -8.01 |
| 50 % | -3.89 | +3.00 | -3.89 |
| 80 % | -1.42 | +5.47 | -1.42 |

Basic method vs advanced (BAU): total damages 70.10 vs 27.50 M USD/yr; contrails
188 455 vs 0 t CO2eq/yr (83 % vs 0 % of the climate impact).

## Monte Carlo at FL362 (225 hPa), t CO2eq/yr, median [5-95 %]

BAU 45 620 [18 886-110 130]; SAF 28 063 [11 619-67 629]; avoided 17 584 [7 175-42 953].
At FL428 every sample gives 0.
