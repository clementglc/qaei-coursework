"""
All modelling assumptions for the QAEI coursework (AERO70042, Imperial College London).

Airline: "premium" charter -- Gulfstream G650ER, 2 x Rolls-Royce BR725,
Los Angeles (LAX) <-> Mykonos (JMK), 1 round trip per day, load factor 60 %.
Data set name: LONG.

Every number used by emissions.py / main.py lives here, with its source.
"T1" = QAEI Tutorial 1 slides (Dr S. Eastham, 2026), worked "Albion" example.
"""

import os

import numpy as np

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
EARTH_RADIUS_M = 6371.0e3   # mean Earth radius [m] (T1 / problem sheet 1)
G0 = 9.80665                # standard gravity [m s-2] (ISA definition)
R_AIR = 287.053             # specific gas constant of dry air [J kg-1 K-1] (ISA, = 8.314/0.02897)
GAMMA_AIR = 1.4             # ratio of specific heats of air [-]

# ISA (ICAO Standard Atmosphere, Doc 7488), troposphere + lower stratosphere
ISA_T0 = 288.15             # sea-level temperature [K]
ISA_P0 = 101325.0           # sea-level pressure [Pa]
ISA_LAPSE = 0.0065          # tropospheric lapse rate [K m-1], valid 0-11 km
ISA_Z_TROPOPAUSE = 11000.0  # [m]; isothermal layer 11-20 km at 216.65 K

# ---------------------------------------------------------------------------
# Route (T1 airport sheet). Coordinates in (deg, min, sec, hemisphere).
# ---------------------------------------------------------------------------
LAX = {"name": "Los Angeles (LAX)", "lat": (33, 56, 33, "N"), "lon": (118, 24, 29, "W")}
JMK = {"name": "Mykonos (JMK)",     "lat": (37, 26, 6, "N"),  "lon": (25, 20, 53, "E")}

FLIGHTS_PER_DAY = 2          # 1 round trip per day (coursework specification)
DAYS_PER_YEAR = 365
FLIGHTS_PER_YEAR = FLIGHTS_PER_DAY * DAYS_PER_YEAR   # = 730
# Outbound and return legs are assumed identical (same great circle, same fuel).

# Reference distance used by the pre-computed pyContrails runs
# (data/QAEI_Contrails/LONG_*.npz, variable distance_in_km) -- used only as a check.
CONTRAIL_FILE_DISTANCE_KM = 11236.96

# ---------------------------------------------------------------------------
# Aircraft: Gulfstream G650ER (T1 aircraft sheet)
# ---------------------------------------------------------------------------
MTOW_KG = 47000.0            # maximum take-off weight
MAX_FUEL_KG = 21900.0        # maximum fuel capacity
SEATS = 19
PAX_MASS_KG = 100.0          # passenger + baggage (T1 worked example)
LOAD_FACTOR = 0.60           # coursework specification (premium airline)
CRUISE_MACH = 0.88           # T1 aircraft sheet
LIFT_TO_DRAG = 17.0          # cruise L/D (T1 aircraft sheet)

# Operating empty weight, estimated as MTOW minus full payload minus full fuel:
# 47.0 - 19 x 0.1 - 21.9 = 23.2 t (agreed assumption; the real G650ER OEW is
# close to 24-25 t, so this is a slight underestimate).
OEW_KG = MTOW_KG - SEATS * PAX_MASS_KG - MAX_FUEL_KG
PAYLOAD_KG = LOAD_FACTOR * SEATS * PAX_MASS_KG       # = 1 140 kg
# Mass at the END of cruise (Breguet is written from the end mass). No reserve
# fuel is carried (simplification agreed for this project).
MASS_END_OF_CRUISE_KG = OEW_KG + PAYLOAD_KG          # = 24 340 kg

# ---------------------------------------------------------------------------
# Fuel and Breguet range equation (T1)
#   m_fuel = m_end * (exp(c d) - 1),  c = g / (L/D * LHV * eta)
# ---------------------------------------------------------------------------
FUEL_LHV_J_PER_KG = 43.2e6   # Jet-A lower heating value (T1)
ETA_OVERALL = 0.30           # overall propulsive efficiency (T1)
ETA_SENSITIVITY = [0.25, 0.30, 0.35]   # sensitivity range on eta

# Fuel-based emission indices [kg / kg fuel] (T1; Lee et al. 2021)
EI_CO2 = 3.16
EI_H2O = 1.24

# ---------------------------------------------------------------------------
# Cruise altitude: GEOS-Chem L72 vertical grid, level 32.
# data/Emissions/LONG.nc puts all NOx in level 32 (checked at run time in main.py).
# Hybrid coefficients at the bottom (edge 32) and top (edge 33) of level 32,
# P_edge = Ap + Bp * P_surf; level midpoint = mean of its two edge pressures.
# Source: "GEOS-Chem Classic vertical grids", 72-level grid,
#   https://geos-chem.readthedocs.io/en/latest/supplemental-guides/vertical-grids.html
#   (values from GeosUtil/pressure_mod.F90).
# Result: p_mid = 163.66 hPa -> ISA pressure altitude 13 056 m (FL428),
#   T = 216.65 K. (The GEOS-Chem page lists 13.134 km for this level; we use
#   the ISA pressure altitude, consistent with reading T and p from ISA.)
# ---------------------------------------------------------------------------
GC_CRUISE_LEVEL = 32                       # 1-based level index, positive up
GC_AP_HPA = {32: 176.93, 33: 150.393}      # edge index -> Ap [hPa]
GC_BP = {32: 8.175413e-09, 33: 0.0}        # edge index -> Bp [-]
GC_SURFACE_PRESSURE_HPA = 1013.25          # sea-level column, as in the GEOS-Chem table

# ---------------------------------------------------------------------------
# Engine: Rolls-Royce BR725, 2 per aircraft. ICAO Aircraft Engine Emissions
# Databank (EEDB), as given on the T1 engine sheet.
# Mode order everywhere: take-off, climb-out, approach, idle.
# ---------------------------------------------------------------------------
N_ENGINES = 2
LTO_MODES = ["takeoff", "climbout", "approach", "idle"]
EEDB = {
    "fuel_flow_kg_s": np.array([0.789, 0.650, 0.221, 0.085]),   # per engine
    "EI_NOx_g_kg":    np.array([16.92, 13.32, 7.81, 3.38]),     # as NO2
    "EI_nvPM_mass_mg_kg": np.array([216.7, 227.3, 20.8, 22.4]),
    "EI_nvPM_num_per_kg": np.array([1.13e15, 1.65e15, 1.09e15, 1.34e15]),
}

# ICAO LTO times in mode [min] (T1). "Idle" = taxi-in + taxi-out (26 min).
LTO_TIMES_MIN = np.array([0.7, 2.2, 4.0, 26.0])

# ---------------------------------------------------------------------------
# Boeing Fuel Flow Method 2 (BFFM2) -- DuBois & Paynter (2006), SAE 2006-01-1987
# ---------------------------------------------------------------------------
# Installation correction factors applied to the EEDB reference fuel flows
# (take-off, climb-out, approach, idle) before the log-log fit.
BFFM2_INSTALLATION_FACTORS = np.array([1.010, 1.013, 1.020, 1.100])
# Specific humidity at cruise [kg/kg]: dry air assumed (q = 0), so
# H = -19 (q - 0.0063) = +0.1197 and exp(H) = 1.127.
SPECIFIC_HUMIDITY = 0.0
# nvPM "basic" method: EEDB nvPM EIs interpolated at the sea-level-equivalent
# fuel flow W_ff (same installation-corrected fuel-flow axis as NOx).
# Interpolation is piecewise LINEAR in fuel flow (not log-log): the BR725 nvPM
# EIs are not monotonic in thrust (~21 mg/kg at approach/idle, ~227 mg/kg at
# climb-out, 217 at take-off), so a power-law fit between modes has no physical
# basis; linear interpolation between certification points is the simplest
# assumption that reproduces the EEDB values exactly. Values outside the EEDB
# fuel-flow range are clipped to the nearest mode.
# LIMITATION OF THE BASIC METHOD: the nvPM EIs are NOT corrected for altitude.
# Unlike NOx (BFFM2 applies the delta/theta and humidity corrections), the
# EEDB nvPM values are sea-level ground-test values and are used as such at
# 13 km; changes in combustor inlet conditions, and hence in soot formation
# and oxidation, at cruise are ignored. An altitude-aware method such as MEEM
# (Ahrens et al. 2022) would address this (candidate advanced method, set 1).

# ---------------------------------------------------------------------------
# Output grid
# ---------------------------------------------------------------------------
GRID_RES_DEG = 1.0          # 1 deg x 1 deg, same as data/Emissions/LONG.nc
GRID_DZ_M = 100.0           # vertical slices of the 3D fuel grid (specification table)
GRID_ZMAX_M = 16000.0       # top of the 3D grid (> G650ER ceiling, 51 000 ft = 15.5 km)
WAYPOINT_SPACING_KM = 1.0   # great-circle discretisation for gridding

# ---------------------------------------------------------------------------
# Set 2 -- atmospheric composition (QAEI Tutorial 2; specification Appendix B)
# ---------------------------------------------------------------------------
# GEOS-Chem responses in data/GC_Output are for a reference emission of
# 28.1 Gg NOx/yr (NO2 mass basis) on the route (specification, Appendix B).
# Responses are scaled linearly: f = (annual cruise NOx) / GC_REF_NOX_KG.
# Note: data/Emissions/LONG.nc actually integrates to 28.0 Gg NOx/yr (0.4 %
# lower); we keep the specification value 28.1 Gg.
GC_REF_NOX_KG = 28.1e6
M_O3_KG_MOL = 47.997e-3      # molar mass of O3 [kg/mol]
DU_MOL_M2 = 4.4615e-4        # 1 Dobson unit = 2.687e20 molecules/m2 = 4.4615e-4 mol/m2 (T2)

# ---------------------------------------------------------------------------
# Set 3 -- contrails (QAEI Tutorial 3; specification Appendix B), basic method
# Pre-computed pyContrails (CoCiP) runs, 2019 meteorology, one flight per day
# LAX -> JMK: data/QAEI_Contrails/LONG_MM.npz, ef = energy forcing per flight [J].
# Specification assumption: the return leg has the same EF per km as the
# outbound leg, so annual EF = mean(ef / distance_in_km) x distance x 730.
#
# CO2-equivalent (GWP100-style, as in T3/T4, Teoh et al. 2020):
#   CO2eq [kg] = EF [J] x efficacy / (AGWP100_CO2 x A_Earth x seconds per year)
# Check with the T3 "Albion" example: -2.1e12 J/flight x 1 460 flights/yr
#   -> -910 t CO2eq/yr (reproduced with these constants).
# ---------------------------------------------------------------------------
CONTRAIL_EFFICACY = 0.42      # ERF/RF efficacy of contrail cirrus (Lee et al. 2021; used by Teoh et al. 2020; T3/T4)
AGWP100_CO2 = 8.8e-14         # [W m-2 yr kg-1] absolute GWP of CO2 over 100 yr (value given in PS5 data and T4)
EARTH_AREA_M2 = 4.0 * np.pi * EARTH_RADIUS_M ** 2   # = 5.10e14 m2
SECONDS_PER_YEAR = 365.25 * 86400.0

# ---------------------------------------------------------------------------
# Set 3 -- contrails, ADVANCED method ("cocip_sample")
# CoCiP (pycontrails 0.66.1) run by us on a sample of 2019 flights (departure
# 01:00 UTC as in LONG_MM.npz), ERA5 reanalysis 0.25 deg, regional domain
# [85N, 140W, 20N, 60E], G650ER/BR725 performance and nvPM EI from set 1, for
# BAU and SAF (nvPM x 0.5). main.py only reads the pre-computed CSV files below.
# Validation: at 250 hPa the daily EF of the 15th correlates with the LONG files
# (r = 0.96, tests/cocip_validation_250.py).
# Reference: set-1 cruise level (163.7 hPa, 13 056 m ISA); sensitivity: 225 hPa
# (11 037 m), plus an altitude table 250 -> 163.7 hPa.
# Humidity: ExponentialBoostLatitudeCorrectionHumidityScaling = reference
# ("ref"), none = uncertainty case (choices validated by the user).
# Annual EF = mean EF per km of the sample x route distance x 730.
# ---------------------------------------------------------------------------
# Updated 2026-12-06: larger sample and altitude sensitivity. CSV files written
# by tests/ scripts (main.py only reads them):
#   day15 / day16: tests/cocip_altitude_sensitivity.py, 24 flights (15th and
#     16th of each month), 250 / 225 / 200 / 180 / 163.7 hPa, met 150-300 hPa.
#     On the 16th the met ends 10 h after arrival: used at 163.7 hPa only if no
#     contrail reached that time (checked), never for EF magnitudes elsewhere.
#   weekly: tests/cocip_52flights.py, one flight per week of 2019 at 163.7 hPa
#     (as many as the CDS delivered before the deadline; the 15th are in day15).
# Reference (163.7 hPa): every flight of the three files. Other levels: the 15th
# only (full met), the same 12 days for every level.
COCIP_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_advanced")
COCIP_FILES = {"day15": "cocip_altitude_sensitivity_day15.csv",
               "day16": "cocip_altitude_sensitivity_day16.csv",
               "weekly": "cocip_52flights_results.csv"}
COCIP_REFERENCE_HPA = 163.7          # set-1 cruise level of the G650ER (13 056 m ISA)
COCIP_SENSITIVITY_HPA = 225.0        # set-4 sensitivity (choice validated by the user)
COCIP_ALTITUDE_LEVELS_HPA = (250.0, 225.0, 200.0, 180.0, 163.7)
COCIP_REFERENCE_HUMIDITY = "ref"
# Monte Carlo on the contrail CO2eq: bootstrap of the flights (meteorology,
# BAU and SAF of the same day kept together), humidity scaling ref/none with
# probability 1/2 each, efficacy ~ triangular(0.21, 0.42, 0.63) (+-50 % around
# Lee et al. 2021; conventional range, no source for the bounds).
CONTRAIL_EFFICACY_TRIANGULAR = (0.21, 0.42, 0.63)
MC_SAMPLES = 10_000
MC_SEED = 42

# Departure time. The specification (Appendix B) says every flight takes off
# at 09:00 UTC ("not local time!"), the T3 slide says "9 am local", but ALL
# 365 timestamps in LONG_MM.npz are 01:00 UTC. Nothing is corrected here: the
# question has been put to the module lead. In local time at LAX, 01:00 UTC is
# 17:00 PST (UTC-8, winter) or 18:00 PDT (UTC-7, summer) on the PREVIOUS
# calendar day, i.e. an evening departure and a largely night-time flight.
# US daylight saving time in 2019 (Energy Policy Act 2005: 2nd Sunday of March
# to 1st Sunday of November, 02:00 local):
LAX_UTC_OFFSET_STANDARD_H = -8
LAX_UTC_OFFSET_DST_H = -7
LAX_DST_2019_UTC = ("2019-03-10T10:00", "2019-11-03T09:00")   # [start, end) in UTC

# ---------------------------------------------------------------------------
# Set 4 -- impacts (QAEI Tutorial 4, annotated 2025 edition; to be checked
# against the 2026 tutorial on 7 Dec.), basic method
# ---------------------------------------------------------------------------
# Population: data/GC_Output/Population_2015_c48.nc (variable pop, 2015,
# 7.35e9 people). Adults aged 30+ = 65 % of the population (T4 assumption,
# applied uniformly to every cell -- in reality the age structure varies a lot
# between countries).
POP_FRACTION_30PLUS = 0.65

# PM2.5 mortality, US EPA log-linear concentration-response function
# (all-cause mortality, adults 30+): 1 % increase in risk per ug/m3 (T4).
BETA_PM_PER_UG_M3 = np.log(1.01)
BASELINE_MORTALITY_ALLCAUSE_30PLUS = 0.007      # deaths per person per year (T4)

# O3 mortality, Jerrett et al. (2009, NEJM) long-term respiratory mortality:
# +14 % risk per 10 ppbv (T4). Baseline respiratory mortality 490 per million
# per year, applied to adults 30+ (T4).
# Limitation: Jerrett's exposure metric is a seasonal (April-September) mean of
# daily maximum 1-h ozone, and T4 mentions MDA8 ozone; we only have ANNUAL-MEAN
# surface O3 changes from GEOS-Chem, which is not the same metric.
BETA_O3_PER_PPBV = np.log(1.14) / 10.0
BASELINE_MORTALITY_RESP_30PLUS = 490e-6         # deaths per person per year (T4)

# Check against the T4 worked "Albion" example: P30+ = 5.3e9 (65 % of 8.2e9),
# dPM2.5 = 0.012 ng/m3, dO3 = 0.2 pptv -> about 4.5 (PM2.5) and 6.8 (O3)
# deaths per year (tested at run time in impacts.py).
ALBION_TEST = {"P30": 5.3e9, "dPM_ng_m3": 0.012, "dO3_pptv": 0.2,
               "expected_PM": 4.5, "expected_O3": 6.8}

# Climate, GWP100 (t CO2eq):
#   CO2: mass of CO2 from set 1; contrails: set 3 (already in CO2eq);
#   NOx: GWP100 = 34.7 per kg NOx on an NO2 basis (Lee et al. 2020, net
#   aviation NOx effect, as used in T2).
GWP100_NOX = 34.7

# Valuation, USD2024.
# Value of a statistical life: US EPA 7.4 M USD2006, updated with the T4
# formula VSL_y = VSL_2006 x (D_y / D_2006) x (G_y / G_2006)^0.7 (D = price
# deflator, G = real income per capita, income elasticity 0.7) -> ~17 M USD2024.
# Applied to every death worldwide (T4 choice). This is debatable for global
# impacts: most of the deaths here occur outside the US (China, India,
# Europe), where income-adjusted VSLs would be much lower; an equity-weighted
# or country-specific VSL would change the health cost substantially.
VSL_2006_USD = 7.4e6
DEFLATOR_RATIO_2024_2006 = 1.49     # D_2024 / D_2006 (T4)
INCOME_RATIO_2024_2006 = 1.86       # G_2024 / G_2006 (T4)
VSL_INCOME_ELASTICITY = 0.7
VSL_USD = VSL_2006_USD * DEFLATOR_RATIO_2024_2006 * INCOME_RATIO_2024_2006 ** VSL_INCOME_ELASTICITY

# Social cost of carbon: 226 USD2024 per t CO2 (US EPA 2023, 2 % near-term
# Ramsey discounting; 190 USD2020 updated to 2024 in T4). Applied to the CO2,
# NOx and contrail CO2eq alike.
SCC_USD_PER_T_CO2 = 226.0

# Fuel price: 2024 average jet fuel price 99 USD/barrel (IATA, fuel fact
# sheet), 1 barrel = 158.987 L, jet fuel density 0.8 kg/L -> ~0.78 USD/kg.
# SAF price = BAU price x fuel_price_factor (x2, coursework specification).
JET_FUEL_PRICE_USD_PER_BBL = 99.0
LITRES_PER_BARREL = 158.987
JET_FUEL_DENSITY_KG_L = 0.8
JET_FUEL_PRICE_USD_PER_KG = JET_FUEL_PRICE_USD_PER_BBL / (LITRES_PER_BARREL * JET_FUEL_DENSITY_KG_L)

# Sensitivity only (not in numerical.dat): SAF life-cycle CO2 reduction.
# The specification gives no CO2 benefit for SAF; we show 0, 50 and 80 %.
SAF_LIFECYCLE_CO2_REDUCTION_SENSITIVITY = [0.0, 0.5, 0.8]

# ---------------------------------------------------------------------------
# Scenarios (coursework specification). Each scenario multiplies the BAU
# emission indices / fuel price; the fuel burn itself is unchanged.
#   BAU: conventional kerosene.
#   SAF: sulphur-free SAF -- NOx -5 %, nvPM -50 % (mass and number), fuel 2x
#        more expensive. The combustion CO2 EI (3.16) is kept, as nothing else
#        is specified (no life-cycle CO2 credit is taken).
# Note: the GEOS-Chem data respond to NOx only, so the "sulphur-free" effect
# of SAF on surface PM2.5 (less sulphate) is NOT modelled: the SAF change in
# O3 and PM2.5 comes only from the 5 % NOx cut.
# Likewise, the pre-computed contrail data (basic method, set 3) do not respond
# to nvPM: SAF contrails are kept IDENTICAL to BAU, although -50 % nvPM would
# reduce ice-crystal numbers and contrail forcing in reality. The advanced
# method (our CoCiP runs) models SAF contrails with nvPM x 0.5.
# ---------------------------------------------------------------------------
SCENARIOS = {
    "BAU": {"NOx_factor": 1.00, "nvPM_factor": 1.0, "fuel_price_factor": 1.0, "sulphur_free": False},
    "SAF": {"NOx_factor": 0.95, "nvPM_factor": 0.5, "fuel_price_factor": 2.0, "sulphur_free": True},
}

# ---------------------------------------------------------------------------
# Method selection. main.py runs every set with METHODS_BASIC into
# Results_Basic/, then with METHODS_ADVANCED into Results_Advanced/.
# Each key is a swappable step; see the registries in emissions.py.
# ---------------------------------------------------------------------------
METHODS_BASIC = {
    "cruise_fuel": "breguet",       # emissions.CRUISE_FUEL_METHODS
    "nvpm": "eedb_interp",          # emissions.NVPM_METHODS
    "contrails": "precomputed",     # contrails.CONTRAIL_METHODS (set 3)
}
# Advanced method: set 3 (contrails) with our own CoCiP runs; sets 1, 2 and 4
# unchanged. None = skip the advanced run.
METHODS_ADVANCED = {**METHODS_BASIC, "contrails": "cocip_sample"}
