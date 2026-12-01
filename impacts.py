"""
Set 4 -- Impacts (QAEI coursework), basic method.

Health: premature deaths from surface PM2.5 (US EPA, all-cause, 30+) and O3
(Jerrett et al. 2009, respiratory, 30+), computed cell by cell on the C48
cubed-sphere grid. Climate: GWP100 CO2-equivalent of CO2, NOx and contrails.
Valuation in USD2024 with a VSL and the social cost of carbon (QAEI Tutorial 4).
All constants come from config.py.
"""

import numpy as np

import config as cfg


# ---------------------------------------------------------------------------
# Health
# ---------------------------------------------------------------------------
def deaths_pm25(P30, dPM_ug_m3):
    """EPA log-linear CRF: sum of P30 x y0 x (exp(beta dPM) - 1). Works on
    arrays (per cell) or scalars (exposure-based)."""
    return float(np.sum(P30 * cfg.BASELINE_MORTALITY_ALLCAUSE_30PLUS
                        * np.expm1(cfg.BETA_PM_PER_UG_M3 * dPM_ug_m3)))


def deaths_o3(P30, dO3_ppbv):
    """Jerrett log-linear CRF: sum of P30 x y0_resp x (exp(beta dO3) - 1)."""
    return float(np.sum(P30 * cfg.BASELINE_MORTALITY_RESP_30PLUS
                        * np.expm1(cfg.BETA_O3_PER_PPBV * dO3_ppbv)))


def calc_mortality(population, composition):
    """
    Annual premature deaths attributable to the airline.
    population: people per cell [6, 48, 48] (2015); composition: output of
    composition.composition_summary (dO3_sfc in mol/mol, dPM_sfc in ug/m3).
    Gridded calculation (used) + exposure-based check (population-weighted
    mean change applied to the whole 30+ population).
    """
    P30 = cfg.POP_FRACTION_30PLUS * population
    d_pm = deaths_pm25(P30, composition["dPM_sfc"])
    d_o3 = deaths_o3(P30, composition["dO3_sfc"] * 1e9)
    P30_total = P30.sum()
    return {
        "P30_total": P30_total,
        "deaths_PM25": d_pm,
        "deaths_O3": d_o3,
        "deaths_total": d_pm + d_o3,
        "deaths_PM25_from_exposure": deaths_pm25(P30_total, composition["exposure_PM_ug_m3"]),
        "deaths_O3_from_exposure": deaths_o3(P30_total, composition["exposure_O3_ppbv"]),
    }


def albion_check():
    """Reproduce the T4 worked example (about 4.5 PM2.5 and 6.8 O3 deaths/yr)."""
    t = cfg.ALBION_TEST
    d_pm = deaths_pm25(t["P30"], t["dPM_ng_m3"] * 1e-3)
    d_o3 = deaths_o3(t["P30"], t["dO3_pptv"] * 1e-3)
    ok = abs(d_pm - t["expected_PM"]) < 0.15 and abs(d_o3 - t["expected_O3"]) < 0.15
    return d_pm, d_o3, ok


# ---------------------------------------------------------------------------
# Climate
# ---------------------------------------------------------------------------
def calc_climate(annual_CO2_kg, annual_NOx_kg, contrail_co2eq_t):
    """GWP100 CO2-equivalent [t CO2eq/yr] of CO2, NOx (NO2 basis) and contrails."""
    co2 = annual_CO2_kg / 1e3
    nox = annual_NOx_kg * cfg.GWP100_NOX / 1e3
    return {"CO2_t": co2, "NOx_tCO2eq": nox, "contrails_tCO2eq": contrail_co2eq_t,
            "total_tCO2eq": co2 + nox + contrail_co2eq_t}


# ---------------------------------------------------------------------------
# Valuation
# ---------------------------------------------------------------------------
def calc_valuation(climate, mortality, annual_fuel_kg, fuel_price_factor=1.0):
    """Damages and fuel cost in USD2024 per year."""
    scc, vsl = cfg.SCC_USD_PER_T_CO2, cfg.VSL_USD
    v = {
        "cost_climate_CO2_usd": climate["CO2_t"] * scc,
        "cost_climate_NOx_usd": climate["NOx_tCO2eq"] * scc,
        "cost_climate_contrails_usd": climate["contrails_tCO2eq"] * scc,
        "cost_aq_O3_usd": mortality["deaths_O3"] * vsl,
        "cost_aq_PM25_usd": mortality["deaths_PM25"] * vsl,
    }
    v["cost_climate_total_usd"] = (v["cost_climate_CO2_usd"] + v["cost_climate_NOx_usd"]
                                   + v["cost_climate_contrails_usd"])
    v["cost_aq_total_usd"] = v["cost_aq_O3_usd"] + v["cost_aq_PM25_usd"]
    v["damages_total_usd"] = v["cost_climate_total_usd"] + v["cost_aq_total_usd"]
    v["fuel_price_usd_per_kg"] = cfg.JET_FUEL_PRICE_USD_PER_KG * fuel_price_factor
    v["fuel_cost_usd"] = annual_fuel_kg * v["fuel_price_usd_per_kg"]
    return v


def intensity_indicators(damages_usd, distance_km):
    """Damages per passenger (19 seats x load factor x flights) and per
    available seat-km (ASK = 19 seats x distance x flights)."""
    passengers = cfg.SEATS * cfg.LOAD_FACTOR * cfg.FLIGHTS_PER_YEAR
    ask = cfg.SEATS * distance_km * cfg.FLIGHTS_PER_YEAR
    return {"passengers_per_year": passengers, "ASK_per_year": ask,
            "damages_per_passenger_usd": damages_usd / passengers,
            "damages_per_ASK_usd": damages_usd / ask}


def saf_balance(val_bau, val_saf):
    """Net benefit of SAF [USD/yr] = (damages BAU - damages SAF) - fuel surcharge.
    Positive = SAF worth it."""
    avoided = val_bau["damages_total_usd"] - val_saf["damages_total_usd"]
    surcharge = val_saf["fuel_cost_usd"] - val_bau["fuel_cost_usd"]
    return {"avoided_damages_usd": avoided, "fuel_surcharge_usd": surcharge,
            "net_benefit_usd": avoided - surcharge}


def saf_balance_lifecycle_co2(val_bau, val_saf, reduction):
    """Sensitivity: same balance if SAF also cuts the CO2 climate damage by
    `reduction` (life-cycle credit; not in the specification)."""
    extra = reduction * val_saf["cost_climate_CO2_usd"]
    b = saf_balance(val_bau, val_saf)
    return {"reduction": reduction, "avoided_damages_usd": b["avoided_damages_usd"] + extra,
            "fuel_surcharge_usd": b["fuel_surcharge_usd"],
            "net_benefit_usd": b["net_benefit_usd"] + extra}
