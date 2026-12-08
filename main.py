"""
QAEI coursework -- annual climate and air-quality impacts of a fictional
airline (Gulfstream G650ER, LAX <-> JMK).

Usage (with the qaei conda environment ACTIVATED):
    python main.py path/to/data

path/to/data must contain Emissions/, GC_Output/ and QAEI_Contrails/.
Runs every set for every scenario (BAU, then SAF) with the basic methods into
Results_Basic/, then with config.METHODS_ADVANCED into Results_Advanced/.

Advanced method: set 3 (contrails) from our own CoCiP runs, pre-computed in
data_advanced/cocip_weekly_full.csv by tests/cocip_weekly_full.py (52 weekly
flights of 2019, 250 -> 163.7 hPa, BAU / SAF, humidity scaling ref / none).
"""

import os
import sys

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap
import cartopy.crs as ccrs
import cartopy.feature as cfeature

import config as cfg
import emissions as em
import composition as comp
import contrails as con
import impacts as imp


# ---------------------------------------------------------------------------
# Input-data checks
# ---------------------------------------------------------------------------
def check_inputs(data_dir, mission):
    """Consistency checks between our assumptions and the provided data."""
    print("Input-data checks")
    # 1. distance vs pre-computed contrail runs
    npz = np.load(os.path.join(data_dir, "QAEI_Contrails", "LONG_01.npz"))
    d_file = float(np.atleast_1d(npz["distance_in_km"])[0])
    d_ours = mission["distance_m"] / 1e3
    print(f"  Great-circle distance: {d_ours:,.2f} km vs {d_file:,.2f} km in "
          f"LONG_01.npz ({100 * (d_ours / d_file - 1):+.3f} %)")
    # 2. emission level in LONG.nc
    ds = xr.open_dataset(os.path.join(data_dir, "Emissions", "LONG.nc"))
    nox = ds["nox"].isel(time=0)
    per_level = (nox > 0).sum(dim=("lat", "lon")).values
    levels = [int(v) for v in ds["lev"].values[per_level > 0]]
    print(f"  LONG.nc: NOx emitted on level(s) {levels} "
          f"(config uses level {cfg.GC_CRUISE_LEVEL})")
    if levels != [cfg.GC_CRUISE_LEVEL]:
        print("  WARNING: emission level differs from config.GC_CRUISE_LEVEL")
    footprint = (nox.sel(lev=cfg.GC_CRUISE_LEVEL) > 0).values
    ds.close()
    return footprint


# ---------------------------------------------------------------------------
# Set 1 -- emissions
# ---------------------------------------------------------------------------
def flight_emissions(mission, methods, scenario=cfg.SCENARIOS["BAU"], eta=cfg.ETA_OVERALL):
    """Cruise fuel and emissions of ONE flight with the chosen methods and
    scenario (the scenario scales the NOx and nvPM EIs; fuel is unchanged)."""
    fuel = em.cruise_fuel(mission, method=methods["cruise_fuel"], eta=eta)
    Wf = fuel / mission["time_s"] / cfg.N_ENGINES          # kg/s per engine
    EI_NOx, nox_details = em.NOx_EI(Wf, mission)
    EI_nvPM_mass, EI_nvPM_num = em.nvPM_EI(Wf, mission, method=methods["nvpm"])
    EI_NOx *= scenario["NOx_factor"]
    EI_nvPM_mass *= scenario["nvPM_factor"]
    EI_nvPM_num *= scenario["nvPM_factor"]
    return {
        "eta": eta,
        "fuel_kg": fuel,
        "fuel_flow_per_engine_kg_s": Wf,
        "W_ff_kg_s": nox_details["W_ff_kg_s"],
        "EI_NOx_SL_g_kg": nox_details["EI_SL_g_kg"],
        "EI_NOx_g_kg": EI_NOx,
        "EI_nvPM_mass_mg_kg": EI_nvPM_mass,
        "EI_nvPM_num_per_kg": EI_nvPM_num,
        "CO2_kg": fuel * cfg.EI_CO2,
        "H2O_kg": fuel * cfg.EI_H2O,
        "NOx_kg": fuel * EI_NOx * 1e-3,
        "nvPM_mass_kg": fuel * EI_nvPM_mass * 1e-6,
        "nvPM_number": fuel * EI_nvPM_num,
    }


def print_mission(mission, flight):
    h = mission["time_s"] / 3600
    print("\nSet 1 -- emissions")
    print(f"  Route: {cfg.LAX['name']} {mission['origin'][0]:.4f}, {mission['origin'][1]:.4f}"
          f" -> {cfg.JMK['name']} {mission['destination'][0]:.4f}, {mission['destination'][1]:.4f}")
    print(f"  Distance: {mission['distance_m'] / 1e3:,.1f} km")
    print(f"  Cruise: level {cfg.GC_CRUISE_LEVEL}, p = {mission['p_Pa'] / 100:.2f} hPa, "
          f"z = {mission['altitude_m']:,.0f} m ({mission['altitude_m'] / 0.3048:,.0f} ft), "
          f"T = {mission['T_K']:.2f} K")
    print(f"  Speed: a = {mission['sound_speed_m_s']:.1f} m/s, V = {mission['V_m_s']:.1f} m/s "
          f"({mission['V_m_s'] * 3.6:.0f} km/h)")
    print(f"  Cruise time: {mission['time_s']:,.0f} s = {int(h)} h {round((h % 1) * 60):02d} min")
    print(f"  Masses: OEW {cfg.OEW_KG:,.0f} kg, payload {cfg.PAYLOAD_KG:,.0f} kg, "
          f"end of cruise {cfg.MASS_END_OF_CRUISE_KG:,.0f} kg, "
          f"start of cruise {cfg.MASS_END_OF_CRUISE_KG + flight['fuel_kg']:,.0f} kg")
    print(f"  Fuel flow per engine: {flight['fuel_flow_per_engine_kg_s']:.4f} kg/s; "
          f"sea-level equivalent W_ff = {flight['W_ff_kg_s']:.4f} kg/s")
    print(f"  EI NOx (BAU): sea level {flight['EI_NOx_SL_g_kg']:.2f} -> cruise "
          f"{flight['EI_NOx_g_kg']:.2f} g/kg (as NO2)")


def print_emissions(name, flight):
    n = cfg.FLIGHTS_PER_YEAR
    print(f"\n  [{name}] EI NOx {flight['EI_NOx_g_kg']:.2f} g/kg, EI nvPM "
          f"{flight['EI_nvPM_mass_mg_kg']:.1f} mg/kg, {flight['EI_nvPM_num_per_kg']:.3e} #/kg")
    print(f"  {'Cruise only':<14}{'per flight':>14}{'per year':>14}")
    rows = [("Fuel", "fuel_kg", "kg"), ("CO2", "CO2_kg", "kg"), ("H2O", "H2O_kg", "kg"),
            ("NOx (NO2)", "NOx_kg", "kg"), ("nvPM mass", "nvPM_mass_kg", "kg"),
            ("nvPM number", "nvPM_number", "#")]
    for label, key, unit in rows:
        print(f"  {label:<14}{flight[key]:>14.4g}{flight[key] * n:>14.4g} {unit}")


def print_lto_and_sensitivity(lto, sensitivity):
    print(f"\n  LTO cycle (not in numerical.dat): per cycle fuel {lto['total']['fuel_kg']:.1f} kg, "
          f"NOx {lto['total']['NOx_kg']:.2f} kg, nvPM {lto['total']['nvPM_mass_kg'] * 1e3:.2f} g, "
          f"{lto['total']['nvPM_number']:.3e} particles")
    for mode, f, nx in zip(cfg.LTO_MODES, lto["fuel_kg"], lto["NOx_kg"]):
        print(f"    {mode:<9} fuel {f:7.1f} kg  NOx {nx:6.3f} kg")
    print("\n  Sensitivity to eta (BAU cruise, per flight):")
    for s in sensitivity:
        print(f"    eta = {s['eta']:.2f}: fuel {s['fuel_kg']:,.0f} kg, "
              f"NOx {s['NOx_kg']:.1f} kg (EI {s['EI_NOx_g_kg']:.2f} g/kg), "
              f"nvPM {s['nvPM_number']:.3e}")


def plot_fuelburn(fuel_kg, lat_c, lon_c, mission, path):
    """Global map of annual cruise fuel burn per 1x1 deg cell [kg km-2]."""
    density = fuel_kg / em.grid_cell_area_km2()
    masked = np.ma.masked_less_equal(density, 0.0)
    # single-hue sequential ramp, light -> dark, without the near-white end
    cmap = ListedColormap(plt.get_cmap("Blues")(np.linspace(0.3, 1.0, 256)))
    fig = plt.figure(figsize=(11, 5.6))
    ax = fig.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
    ax.set_global()
    ax.add_feature(cfeature.LAND, facecolor="#f2f2f2", zorder=0)
    ax.coastlines(linewidth=0.4, color="#808080")
    lon_e = np.append(lon_c - 0.5 * cfg.GRID_RES_DEG, lon_c[-1] + 0.5 * cfg.GRID_RES_DEG)
    lat_e = np.append(lat_c - 0.5 * cfg.GRID_RES_DEG, lat_c[-1] + 0.5 * cfg.GRID_RES_DEG)
    pm = ax.pcolormesh(lon_e, lat_e, masked, cmap=cmap, transform=ccrs.PlateCarree(),
                       norm=LogNorm(vmin=masked.min(), vmax=masked.max()))
    for (la, lo), code in ((mission["origin"], "LAX"), (mission["destination"], "JMK")):
        ax.plot(lo, la, marker="o", markersize=5, color="#1a1a1a", transform=ccrs.PlateCarree())
        ax.text(lo + 2, la - 6, code, fontsize=9, color="#1a1a1a", transform=ccrs.PlateCarree())
    gl = ax.gridlines(draw_labels=True, linewidth=0.3, color="#c0c0c0")
    gl.top_labels = gl.right_labels = False
    cb = fig.colorbar(pm, ax=ax, orientation="horizontal", pad=0.07, shrink=0.6)
    cb.set_label("Cruise fuel burn [kg km$^{-2}$ yr$^{-1}$], 1° × 1° cells")
    total = fuel_kg.sum()
    ax.set_title(f"Annual cruise fuel burn, G650ER LAX–JMK, {cfg.FLIGHTS_PER_YEAR} flights "
                 f"({total / 1e6:.2f} Gg)", fontsize=11)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def grid_annual_fuel(mission, flight, footprint, out_dir):
    """2D map (Fuelburn.png) and 3D grid (1 deg x 1 deg x 100 m, saved as npz)
    of the annual cruise fuel burn."""
    fuel_year = flight["fuel_kg"] * cfg.FLIGHTS_PER_YEAR
    n_wp = int(np.ceil(mission["distance_m"] / 1e3 / cfg.WAYPOINT_SPACING_KM)) + 1
    lat, lon = em.calc_waypoints(*mission["origin"], *mission["destination"], n_wp)
    fuel2d, lat_c, lon_c = em.grid_fuel(lat, lon, fuel_year)
    fuel3d, z_c, _, _ = em.grid_fuel(lat, lon, fuel_year, alt_m=mission["altitude_m"])
    ours = fuel2d > 0
    k_used = np.flatnonzero(fuel3d.sum(axis=(1, 2)))
    print(f"\n  Gridding: {n_wp} waypoints, {ours.sum()} cells with fuel; LONG.nc has "
          f"{footprint.sum()} cells, {np.sum(ours & footprint)} in common; "
          f"max latitude {lat.max():.1f} N")
    print(f"  3D grid {fuel3d.shape} (z, lat, lon): fuel in slice(s) "
          f"{[f'{z_c[k] - cfg.GRID_DZ_M / 2:.0f}-{z_c[k] + cfg.GRID_DZ_M / 2:.0f} m' for k in k_used]}, "
          f"total {fuel3d.sum():.6e} kg (2D total {fuel2d.sum():.6e} kg)")
    np.savez_compressed(os.path.join(out_dir, "fuel_grid_3d.npz"),
                        fuel_kg=fuel3d.astype(np.float32), z_m=z_c, lat=lat_c, lon=lon_c)
    plot_fuelburn(fuel2d, lat_c, lon_c, mission, os.path.join(out_dir, "Fuelburn.png"))


# ---------------------------------------------------------------------------
# Set 2 -- composition
# ---------------------------------------------------------------------------
def print_composition(name, c):
    print(f"\n  [{name}] f = {c['f']:.5f}")
    print(f"    Global O3 burden change: {c['dO3_global_Tg'] * 1e3:+.3f} Gg "
          f"({c['dO3_global_Tg']:+.5f} Tg); mean column {c['dO3_column_DU'] * 1e3:+.4f} mDU")
    print(f"    Population-weighted surface O3: {c['exposure_O3_pptv']:+.4f} pptv "
          f"({c['exposure_O3_ppbv']:+.6f} ppbv); area mean {c['area_mean_O3_pptv']:+.4f} pptv")
    print(f"    Population-weighted surface PM2.5: {c['exposure_PM_ng_m3']:+.5f} ng/m3; "
          f"area mean {c['area_mean_PM_ng_m3']:+.5f} ng/m3")


def composition_maps(gc, c, out_dir):
    nox_t = c["f"] * cfg.GC_REF_NOX_KG / 1e3
    comp.plot_composition_map(
        gc["grid"], c["dO3_sfc"] * 1e12, "Change in annual-mean surface O$_3$ [pptv]",
        f"Surface O$_3$ change, G650ER LAX–JMK (BAU, {nox_t:.0f} t NO$_x$/yr)",
        os.path.join(out_dir, "Ozone.png"))
    comp.plot_composition_map(
        gc["grid"], c["dPM_sfc"] * 1e3, "Change in annual-mean surface PM$_{2.5}$ [ng m$^{-3}$]",
        f"Surface PM$_{{2.5}}$ change, G650ER LAX–JMK (BAU, {nox_t:.0f} t NO$_x$/yr)",
        os.path.join(out_dir, "PM.png"))


# ---------------------------------------------------------------------------
# Set 3 -- contrails
# ---------------------------------------------------------------------------
def print_contrails(cdata, dep, stats, impact):
    print(f"  Files: {impact['n_flights_simulated']} flights, distance_in_km = "
          f"{cdata['distance_km']:,.2f}, {len(cdata['waypoints'])} waypoints, "
          f"max latitude {cdata['waypoints'][:, 1].max():.1f} N")
    print(f"  Departure times in files: {dep['utc']} UTC (specification: 09:00 UTC) "
          f"-> LAX local {dep['lax_local']} "
          f"({dep['n_standard']} flights PST UTC-8, {dep['n_dst']} PDT UTC-7), "
          f"local date {dep['local_date_shift_days']:+d} day. Not corrected (question to module lead).")
    print(f"  EF per flight: mean {impact['mean_ef_per_flight_J']:.3e} J, "
          f"median {impact['median_ef_per_flight_J']:.3e} J; mean per km "
          f"{impact['mean_ef_per_km_J'] / 1e9:.1f} GJ/km")
    print(f"  Flights: {impact['pct_warming']:.1f} % net warming, "
          f"{impact['pct_cooling']:.1f} % net cooling, {impact['pct_zero']:.1f} % ef = 0")
    print(f"  Monthly EF per km [GJ/km]:")
    print(f"    {'month':<6}{'n':>4}{'mean':>9}{'std':>9}{'median':>9}{'min':>9}{'max':>9}")
    for r in stats:
        print(f"    {con.MONTH_NAMES[r['month'] - 1]:<6}{r['n']:>4}" + "".join(
            f"{r[k] / 1e9:>9.1f}" for k in ("mean", "std", "median", "min", "max")))
    print(f"  Annual EF: {impact['annual_ef_J']:.4e} J (mean EF/km x route distance x "
          f"{cfg.FLIGHTS_PER_YEAR}); check sum(365 ef) x 2 = {impact['annual_ef_check_J']:.4e} J")
    print(f"  Contrail climate impact: {impact['annual_co2eq_t']:,.0f} t CO2eq/yr "
          f"(efficacy {cfg.CONTRAIL_EFFICACY}, AGWP100_CO2 {cfg.AGWP100_CO2:g})")



def print_contrails_cocip(results, sens, mc, table):
    """Advanced method: our CoCiP runs (reference level + sensitivity)."""
    print(f"\n  Advanced method (CoCiP, ERA5 2019, humidity scaling "
          f"'{cfg.COCIP_REFERENCE_HUMIDITY}'):")
    for label, imps in (("reference " + results["BAU"]["contrails"]["altitude"],
                         {n: r["contrails"] for n, r in results.items()}),
                        ("sensitivity " + sens["BAU"]["altitude"], sens)):
        for name, c in imps.items():
            print(f"    [{name}] {label}, {c['n_flights_simulated']} flights ({c['met_sources']} met): "
                  f"mean EF {c['mean_ef_per_flight_J']:+.3e} J/flight "
                  f"(LONG files, same days: {c['file_mean_ef_same_days_J']:+.3e}); "
                  f"{c['pct_warming']:.0f} % warming / {c['pct_cooling']:.0f} % cooling / "
                  f"{c['pct_zero']:.0f} % zero; persistent contrails on {c['n_flights_persistent']} "
                  f"flights (95 % upper bound {c['pct_persistent_upper95']:.1f} %); "
                  f"annual {c['annual_co2eq_t']:,.0f} t CO2eq")
    print(f"    Altitude table ({table['n_flights'].max():.0f} weekly flights), t CO2eq/yr [ref scaling; none]:")
    for _, r in table.iterrows():
        print(f"      {r['pressure_hPa']:5.1f} hPa (FL{r['flight_level']:.0f}): persistent "
              f"{r['n_persistent']:.0f}/{r['n_flights']:.0f}, BAU {r['BAU_ref_tCO2eq']:,.0f} "
              f"[{r['BAU_none_tCO2eq']:,.0f}], SAF {r['SAF_ref_tCO2eq']:,.0f} "
              f"[{r['SAF_none_tCO2eq']:,.0f}], SAF change {r['SAF_change_ref_pct']:+.0f} % "
              f"[{r['SAF_change_none_pct']:+.0f} %], vs files x{r['ratio_to_files']:.2f} "
              f"(r = {r['corr_with_files']:.2f})")
    for alt, m in mc.items():
        p = m["percentiles"]
        print(f"    Monte Carlo {alt} ({m['n']} samples), t CO2eq/yr, median [5-95 %]: "
              f"BAU {p['BAU_t'][1]:,.0f} [{p['BAU_t'][0]:,.0f}, {p['BAU_t'][2]:,.0f}], "
              f"SAF {p['SAF_t'][1]:,.0f} [{p['SAF_t'][0]:,.0f}, {p['SAF_t'][2]:,.0f}], "
              f"avoided {p['avoided_t'][1]:,.0f} [{p['avoided_t'][0]:,.0f}, {p['avoided_t'][2]:,.0f}]")


# ---------------------------------------------------------------------------
# Set 4 -- impacts
# ---------------------------------------------------------------------------
def calc_impacts(result, gc, distance_km, scenario):
    """Mortality, climate and valuation for one scenario."""
    n = cfg.FLIGHTS_PER_YEAR
    fl = result["flight"]
    mort = imp.calc_mortality(gc["population"], result["composition"])
    clim = imp.calc_climate(fl["CO2_kg"] * n, fl["NOx_kg"] * n,
                            result["contrails"]["annual_co2eq_t"])
    val = imp.calc_valuation(clim, mort, fl["fuel_kg"] * n, scenario["fuel_price_factor"])
    ind = imp.intensity_indicators(val["damages_total_usd"], distance_km)
    return {"mortality": mort, "climate": clim, "valuation": val, "indicators": ind}


def plot_damages(results, path):
    """Annual damages by component and fuel cost, BAU vs SAF (horizontal stacked bars).
    Categorical slots in fixed order; fuel cost (not a damage) in neutral grey with
    hatching; values written on the segments (the table in the report gives them all)."""
    parts = [("Air quality, O$_3$", "cost_aq_O3_usd", "#2a78d6"),
             ("Air quality, PM$_{2.5}$", "cost_aq_PM25_usd", "#eb6834"),
             ("Climate, CO$_2$", "cost_climate_CO2_usd", "#1baf7a"),
             ("Climate, NO$_x$", "cost_climate_NOx_usd", "#eda100"),
             ("Climate, contrails", "cost_climate_contrails_usd", "#e87ba4")]
    vals = {n: r["impacts"]["valuation"] for n, r in results.items()}
    # contrails drawn only where they matter (about zero with CoCiP at FL428)
    parts = [p for p in parts if p[1] != "cost_climate_contrails_usd"
             or max(abs(v[p[1]]) for v in vals.values()) > 0.01 * vals["BAU"]["damages_total_usd"]]
    names = ["SAF", "BAU"]                                  # BAU on top
    fig, ax = plt.subplots(figsize=(9, 3.0))
    for y, n in enumerate(names):
        left = 0.0
        for label, key, color in parts + [("Fuel cost (not a damage)", "fuel_cost_usd", "#d3d2cd")]:
            w = vals[n][key] / 1e6
            ax.barh(y, w, left=left, height=0.55, color=color, edgecolor="white", linewidth=1.5,
                    hatch="///" if key == "fuel_cost_usd" else None,
                    label=label if y == 0 else None)
            if w > 1.5:
                ax.text(left + w / 2, y, f"{w:.1f}", ha="center", va="center", fontsize=9,
                        color="#0b0b0b")
            left += w
        d, f = vals[n]["damages_total_usd"] / 1e6, vals[n]["fuel_cost_usd"] / 1e6
        ax.text(left + 0.4, y, f"damages {d:.1f} + fuel {f:.1f} = {d + f:.1f}", va="center",
                fontsize=9, color="#52514e")
    ax.set_yticks(range(len(names)), names)
    ax.set_xlim(0, max(v["damages_total_usd"] + v["fuel_cost_usd"] for v in vals.values()) / 1e6 * 1.38)
    ax.set_xlabel("M USD$_{2024}$ per year", color="#0b0b0b")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#8c8b87")
    ax.spines["bottom"].set_color("#8c8b87")
    ax.tick_params(colors="#52514e", labelcolor="#0b0b0b")
    ax.grid(axis="x", color="#e6e5e0", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.02), fontsize=8.5)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def print_impacts(name, r):
    m, c, v, i = r["mortality"], r["climate"], r["valuation"], r["indicators"]
    M = 1e6
    print(f"\n  [{name}] Deaths/yr: O3 {m['deaths_O3']:.3f}, PM2.5 {m['deaths_PM25']:.3f}, "
          f"total {m['deaths_total']:.3f}  (exposure-based check: O3 "
          f"{m['deaths_O3_from_exposure']:.3f}, PM2.5 {m['deaths_PM25_from_exposure']:.3f})")
    print(f"    Climate [t CO2eq/yr]: CO2 {c['CO2_t']:,.0f}, NOx {c['NOx_tCO2eq']:,.0f}, "
          f"contrails {c['contrails_tCO2eq']:,.0f}, total {c['total_tCO2eq']:,.0f}")
    print(f"    Damages [M USD2024/yr]: climate CO2 {v['cost_climate_CO2_usd'] / M:.2f}, "
          f"NOx {v['cost_climate_NOx_usd'] / M:.2f}, contrails {v['cost_climate_contrails_usd'] / M:.2f}; "
          f"air quality O3 {v['cost_aq_O3_usd'] / M:.2f}, PM2.5 {v['cost_aq_PM25_usd'] / M:.2f}; "
          f"TOTAL {v['damages_total_usd'] / M:.2f} "
          f"({100 * v['cost_climate_total_usd'] / v['damages_total_usd']:.0f} % climate)")
    print(f"    Fuel: {v['fuel_price_usd_per_kg']:.3f} USD/kg -> {v['fuel_cost_usd'] / M:.2f} M USD/yr")
    print(f"    Damages per passenger {i['damages_per_passenger_usd']:,.0f} USD "
          f"({i['passengers_per_year']:,.0f} pax/yr); per ASK {i['damages_per_ASK_usd']:.3f} USD "
          f"({i['ASK_per_year']:.3e} ASK/yr)")


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
def write_numerical(path, label, mission, results, extra=None):
    """results: {scenario: {"flight": ..., "composition": ...}}, BAU first.
    extra: advanced-method additions (sensitivity, Monte Carlo), or empty."""
    extra = extra or {}
    advanced = "contrails_sens" in extra
    n = cfg.FLIGHTS_PER_YEAR
    lines = [
        f"# QAEI coursework -- {label}",
        f"# Gulfstream G650ER, LAX <-> JMK, {n} flights per year, cruise only (LTO excluded)",
        "# Each line: [scenario] label = value (units in the label)",
    ]
    for name, r in results.items():
        fl, c = r["flight"], r["composition"]
        s = cfg.SCENARIOS[name]
        lines += [
            "",
            f"## Scenario {name}: NOx x{s['NOx_factor']}, nvPM x{s['nvPM_factor']}, "
            f"fuel price x{s['fuel_price_factor']}, sulphur-free = {s['sulphur_free']}",
            "# Set 1 -- emissions (annual, cruise only)",
            f"[{name}] annual_cruise_fuel_burn_kg = {fl['fuel_kg'] * n:.6e}",
            f"[{name}] annual_cruise_CO2_kg = {fl['CO2_kg'] * n:.6e}",
            f"[{name}] annual_cruise_H2O_kg = {fl['H2O_kg'] * n:.6e}",
            f"[{name}] annual_cruise_NOx_kg_as_NO2 = {fl['NOx_kg'] * n:.6e}",
            f"[{name}] annual_cruise_nvPM_mass_kg = {fl['nvPM_mass_kg'] * n:.6e}",
            f"[{name}] annual_cruise_nvPM_number = {fl['nvPM_number'] * n:.6e}",
            "# Set 2 -- composition (GEOS-Chem response scaled by f = NOx / 28.1 Gg)",
            f"[{name}] GC_scale_factor_f = {c['f']:.6f}",
            f"[{name}] global_O3_burden_change_Tg = {c['dO3_global_Tg']:.6e}",
            f"[{name}] global_mean_O3_column_change_DU = {c['dO3_column_DU']:.6e}",
            f"[{name}] pop_weighted_surface_O3_change_ppbv = {c['exposure_O3_ppbv']:.6e}",
            f"[{name}] pop_weighted_surface_PM25_change_ng_m3 = {c['exposure_PM_ng_m3']:.6e}",
        ]
        ct = r["contrails"]
        if advanced:
            lines += [f"# Set 3 -- contrails, ADVANCED: our CoCiP runs, {ct['n_flights_simulated']} "
                      f"flights of 2019 (one per week; ERA5 from {ct['met_sources']}), cruise level {ct['altitude']}, "
                      f"humidity scaling '{ct['humidity_scaling']}'; % of flights over this sample"]
        else:
            lines += ["# Set 3 -- contrails (pre-computed pyContrails data, 2019 meteorology)"]
            if name != "BAU":
                lines += ["# NOTE: basic method -- pre-computed contrail data do not respond to "
                          "nvPM, so contrails are IDENTICAL to BAU (not modelled for SAF)"]
        lines += [
            f"[{name}] contrail_climate_impact_tCO2eq = {ct['annual_co2eq_t']:.6e}",
            f"[{name}] contrail_flights_net_warming_pct = {ct['pct_warming']:.2f}",
            f"[{name}] contrail_flights_net_cooling_pct = {ct['pct_cooling']:.2f}",
            f"[{name}] contrail_flights_zero_ef_pct = {ct['pct_zero']:.2f}",
            f"[{name}] contrail_annual_energy_forcing_J = {ct['annual_ef_J']:.6e}",
            f"[{name}] contrail_mean_energy_forcing_per_km_J = {ct['mean_ef_per_km_J']:.6e}",
        ]
        if advanced:
            lines += [f"[{name}] contrail_flights_simulated = {ct['n_flights_simulated']}",
                      f"[{name}] contrail_flights_with_persistent_contrails = "
                      f"{ct['n_flights_persistent']}",
                      f"[{name}] contrail_persistent_frequency_upper95_pct = "
                      f"{ct['pct_persistent_upper95']:.2f}"]
        m, cl = r["impacts"]["mortality"], r["impacts"]["climate"]
        v, ind = r["impacts"]["valuation"], r["impacts"]["indicators"]
        lines += [
            "# Set 4 -- impacts (GWP100; USD2024)",
            f"[{name}] deaths_O3_per_year = {m['deaths_O3']:.6e}",
            f"[{name}] deaths_PM25_per_year = {m['deaths_PM25']:.6e}",
            f"[{name}] deaths_total_per_year = {m['deaths_total']:.6e}",
            f"[{name}] climate_CO2_tCO2eq = {cl['CO2_t']:.6e}",
            f"[{name}] climate_NOx_tCO2eq = {cl['NOx_tCO2eq']:.6e}",
            f"[{name}] climate_contrails_tCO2eq = {cl['contrails_tCO2eq']:.6e}",
            f"[{name}] climate_total_tCO2eq = {cl['total_tCO2eq']:.6e}",
            f"[{name}] cost_climate_CO2_USD2024 = {v['cost_climate_CO2_usd']:.6e}",
            f"[{name}] cost_climate_NOx_USD2024 = {v['cost_climate_NOx_usd']:.6e}",
            f"[{name}] cost_climate_contrails_USD2024 = {v['cost_climate_contrails_usd']:.6e}",
            f"[{name}] cost_air_quality_O3_USD2024 = {v['cost_aq_O3_usd']:.6e}",
            f"[{name}] cost_air_quality_PM25_USD2024 = {v['cost_aq_PM25_usd']:.6e}",
            f"[{name}] environmental_damages_total_USD2024 = {v['damages_total_usd']:.6e}",
            f"[{name}] fuel_cost_USD2024 = {v['fuel_cost_usd']:.6e}",
            f"[{name}] damages_per_passenger_USD2024 = {ind['damages_per_passenger_usd']:.6e}",
            f"[{name}] damages_per_ASK_USD2024 = {ind['damages_per_ASK_usd']:.6e}",
        ]
    if "SAF" in results and "BAU" in results:
        b = imp.saf_balance(results["BAU"]["impacts"]["valuation"],
                            results["SAF"]["impacts"]["valuation"])
        lines += [
            "",
            "## SAF vs BAU (USD2024/yr; balance > 0 means SAF is worth it)",
            "# No life-cycle CO2 credit for SAF; "
            + ("SAF contrails from CoCiP with nvPM x 0.5." if advanced
               else "contrails identical (basic method)."),
            f"SAF_avoided_damages_USD2024 = {b['avoided_damages_usd']:.6e}",
            f"SAF_fuel_surcharge_USD2024 = {b['fuel_surcharge_usd']:.6e}",
            f"SAF_net_balance_USD2024 = {b['net_benefit_usd']:.6e}",
        ]
        if "lifecycle" in extra:
            lines += ["# Sensitivity (not in the specification): SAF also cuts the CO2 climate "
                      "damage by a life-cycle reduction R"]
            for red, s in extra["lifecycle"].items():
                lines += [f"lifecycle_R{100 * red:.0f}pct_SAF_net_balance_USD2024 = "
                          f"{s['net_benefit_usd']:.6e}"]
    if advanced:
        alt = extra["contrails_sens"]["BAU"]["altitude"]
        lines += ["", f"## Advanced method -- sensitivity: contrails at {alt} instead of the "
                      f"set-1 cruise level (same weekly flights, same humidity scaling)"]
        for name, ct in extra["contrails_sens"].items():
            v = extra["impacts_sens"][name]["valuation"]
            lines += [
                f"[{name}] sens_contrail_climate_impact_tCO2eq = {ct['annual_co2eq_t']:.6e}",
                f"[{name}] sens_contrail_flights_net_warming_pct = {ct['pct_warming']:.2f}",
                f"[{name}] sens_contrail_flights_net_cooling_pct = {ct['pct_cooling']:.2f}",
                f"[{name}] sens_environmental_damages_total_USD2024 = {v['damages_total_usd']:.6e}",
            ]
        bs = extra["balance_sens"]
        lines += [f"sens_SAF_avoided_damages_USD2024 = {bs['avoided_damages_usd']:.6e}",
                  f"sens_SAF_net_balance_USD2024 = {bs['net_benefit_usd']:.6e}"]
        for red, s in extra.get("lifecycle_sens", {}).items():
            lines += [f"sens_lifecycle_R{100 * red:.0f}pct_SAF_net_balance_USD2024 = "
                      f"{s['net_benefit_usd']:.6e}"]
        lines += [
                  "", "## Advanced method -- Monte Carlo on contrail CO2eq [t/yr]: bootstrap of "
                      "the sampled flights, humidity scaling ref/none (1/2 each), efficacy "
                      f"triangular{cfg.CONTRAIL_EFFICACY_TRIANGULAR}; p05 / p50 / p95"]
        for a, m in extra["mc"].items():
            lines += [f"MC_{a}_flights = {m['n_flights']}"]
            for key, p in m["percentiles"].items():
                lines += [f"MC_{a}_{key}CO2eq = {p[0]:.4e} / {p[1]:.4e} / {p[2]:.4e}"]
        lines += ["", f"## Advanced method -- altitude table ({extra['altitude_table']['n_flights'].max():.0f} weekly flights); "
                      "contrail CO2eq in t/yr, ref humidity scaling [none in brackets]"]
        for _, r in extra["altitude_table"].iterrows():
            tag = f"alt_{r['pressure_hPa']:g}hPa"
            lines += [f"{tag}_flight_level = {r['flight_level']:.0f}",
                      f"{tag}_flights_with_persistent_contrails = {r['n_persistent']:.0f} / "
                      f"{r['n_flights']:.0f}",
                      f"{tag}_BAU_tCO2eq = {r['BAU_ref_tCO2eq']:.4e} [{r['BAU_none_tCO2eq']:.4e}]",
                      f"{tag}_SAF_tCO2eq = {r['SAF_ref_tCO2eq']:.4e} [{r['SAF_none_tCO2eq']:.4e}]",
                      f"{tag}_BAU_tCO2eq_flight_bootstrap_p05_p95 = {r['BAU_ref_p05_tCO2eq']:.4e} / "
                      f"{r['BAU_ref_p95_tCO2eq']:.4e}",
                      f"{tag}_SAF_tCO2eq_flight_bootstrap_p05_p95 = {r['SAF_ref_p05_tCO2eq']:.4e} / "
                      f"{r['SAF_ref_p95_tCO2eq']:.4e}",
                      f"{tag}_SAF_change_pct = {r['SAF_change_ref_pct']:.1f} "
                      f"[{r['SAF_change_none_pct']:.1f}]",
                      f"{tag}_EF_ratio_to_LONG_files = {r['ratio_to_files']:.3f}",
                      f"{tag}_EF_correlation_with_LONG_files = {r['corr_with_files']:.3f}"]
        cb = extra["contrails_basic"]
        lines += ["", "## Basic method for comparison (pre-computed LONG files, 365 flights)",
                  f"basic_contrail_climate_impact_tCO2eq = {cb['annual_co2eq_t']:.6e}",
                  f"basic_contrail_flights_net_warming_pct = {cb['pct_warming']:.2f}"]
    fl = results["BAU"]["flight"]
    lines += [
        "",
        "## Per flight / intermediate values (BAU)",
        f"great_circle_distance_km = {mission['distance_m'] / 1e3:.2f}",
        f"cruise_altitude_m = {mission['altitude_m']:.0f}",
        f"cruise_time_h = {mission['time_s'] / 3600:.3f}",
        f"fuel_per_flight_kg = {fl['fuel_kg']:.1f}",
        f"cruise_EI_NOx_g_per_kg = {fl['EI_NOx_g_kg']:.3f}",
        f"cruise_EI_nvPM_mass_mg_per_kg = {fl['EI_nvPM_mass_mg_kg']:.2f}",
        f"cruise_EI_nvPM_number_per_kg = {fl['EI_nvPM_num_per_kg']:.4e}",
        "",
    ]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def run(data_dir, out_dir, methods, label):
    print(f"\n=== {label}: {methods} -> {out_dir}/ ===")
    os.makedirs(out_dir, exist_ok=True)
    mission = em.cruise_mission()
    footprint = check_inputs(data_dir, mission)
    gc = comp.load_gc_data(data_dir)

    # Set 1 -- emissions, per scenario (BAU first)
    results = {}
    for name, scenario in cfg.SCENARIOS.items():
        results[name] = {"flight": flight_emissions(mission, methods, scenario)}
    print_mission(mission, results["BAU"]["flight"])
    for name in results:
        print_emissions(name, results[name]["flight"])
    sensitivity = [flight_emissions(mission, methods, eta=e) for e in cfg.ETA_SENSITIVITY]
    print_lto_and_sensitivity(em.calc_LTO(), sensitivity)
    grid_annual_fuel(mission, results["BAU"]["flight"], footprint, out_dir)

    # Set 2 -- composition
    print("\nSet 2 -- composition")
    ref = comp.composition_summary(gc, 1.0)
    print_composition("reference, f = 1 (28.1 Gg NOx)", ref)
    for name in results:
        nox_year = results[name]["flight"]["NOx_kg"] * cfg.FLIGHTS_PER_YEAR
        results[name]["composition"] = comp.composition_summary(gc, comp.scale_factor(nox_year))
        print_composition(name, results[name]["composition"])
    composition_maps(gc, results["BAU"]["composition"], out_dir)

    # Set 3 -- contrails. With the basic (pre-computed) method the data do not
    # respond to nvPM, so every scenario gets the BAU contrails (see config.py).
    print("\nSet 3 -- contrails")
    distance_km = mission["distance_m"] / 1e3
    cdata = con.load_contrails(data_dir)
    impact = con.contrail_impact(cdata, distance_km, method="precomputed")   # LONG files
    stats = con.monthly_stats(cdata)
    print_contrails(cdata, con.departure_times(cdata["time"]), stats, impact)
    con.plot_monthly(cdata, stats, os.path.join(out_dir, "contrails_monthly.png"))
    con.plot_hist(cdata, impact, os.path.join(out_dir, "contrails_hist.png"))
    extra = {}
    if methods["contrails"] == "precomputed":
        print("  SAF: contrails kept identical to BAU (pre-computed data do not respond to nvPM).")
        for name in results:
            results[name]["contrails"] = impact
    else:
        cocip = con.load_cocip_results()
        for name in results:
            results[name]["contrails"] = con.contrail_impact(
                cocip, distance_km, method=methods["contrails"], scenario=name)
        extra["contrails_sens"] = {
            name: con.contrail_impact(cocip, distance_km, method=methods["contrails"],
                                      scenario=name, pressure_hPa=cfg.COCIP_SENSITIVITY_HPA)
            for name in results}
        extra["mc"] = {f"{p:g}hPa": con.contrail_monte_carlo(cocip, distance_km, p)
                       for p in (cfg.COCIP_REFERENCE_HPA, cfg.COCIP_SENSITIVITY_HPA)}
        extra["altitude_table"] = con.altitude_table(cocip, distance_km)
        extra["contrails_basic"] = impact
        print_contrails_cocip(results, extra["contrails_sens"], extra["mc"], extra["altitude_table"])
        con.plot_cocip_comparison(cocip, os.path.join(out_dir, "contrails_cocip_vs_files.png"))
        con.plot_monte_carlo(extra["mc"][f"{cfg.COCIP_SENSITIVITY_HPA:g}hPa"],
                             os.path.join(out_dir, "contrails_saf_monte_carlo.png"))
        con.plot_altitude(extra["altitude_table"], impact["annual_co2eq_t"],
                          os.path.join(out_dir, "contrails_altitude.png"))

    # Set 4 -- impacts
    print("\nSet 4 -- impacts")
    d_pm, d_o3, ok = imp.albion_check()
    print(f"  T4 Albion check: PM2.5 {d_pm:.2f} (expected ~4.5), O3 {d_o3:.2f} (expected ~6.8) "
          f"deaths/yr -> {'OK' if ok else 'MISMATCH'}")
    print(f"  VSL = {cfg.VSL_USD / 1e6:.2f} M USD2024; SCC = {cfg.SCC_USD_PER_T_CO2:.0f} USD/t; "
          f"jet fuel {cfg.JET_FUEL_PRICE_USD_PER_KG:.4f} USD/kg; "
          f"P30+ = {cfg.POP_FRACTION_30PLUS * gc['population'].sum():.3e}")
    for name, scenario in cfg.SCENARIOS.items():
        results[name]["impacts"] = calc_impacts(results[name], gc, mission["distance_m"] / 1e3,
                                                scenario)
        print_impacts(name, results[name]["impacts"])
    plot_damages(results, os.path.join(out_dir, "damages_bau_saf.png"))
    val_bau = results["BAU"]["impacts"]["valuation"]
    val_saf = results["SAF"]["impacts"]["valuation"]
    b = imp.saf_balance(val_bau, val_saf)
    print(f"\n  SAF vs BAU [M USD2024/yr]: avoided damages {b['avoided_damages_usd'] / 1e6:+.3f}, "
          f"fuel surcharge {b['fuel_surcharge_usd'] / 1e6:.3f}, "
          f"net balance {b['net_benefit_usd'] / 1e6:+.3f}")
    if "contrails_sens" in extra:
        # same impacts with the contrails of the sensitivity cruise level
        sens_imp = {name: calc_impacts({**results[name], "contrails": extra["contrails_sens"][name]},
                                       gc, distance_km, scenario)
                    for name, scenario in cfg.SCENARIOS.items()}
        extra["impacts_sens"] = sens_imp
        extra["balance_sens"] = imp.saf_balance(sens_imp["BAU"]["valuation"],
                                                sens_imp["SAF"]["valuation"])
        bs = extra["balance_sens"]
        print(f"  Sensitivity, contrails at {cfg.COCIP_SENSITIVITY_HPA:g} hPa: damages BAU "
              f"{sens_imp['BAU']['valuation']['damages_total_usd'] / 1e6:.2f}, SAF "
              f"{sens_imp['SAF']['valuation']['damages_total_usd'] / 1e6:.2f} M USD/yr; SAF "
              f"avoided {bs['avoided_damages_usd'] / 1e6:+.3f}, "
              f"net balance {bs['net_benefit_usd'] / 1e6:+.3f} M USD/yr")
    print("  Sensitivity, SAF life-cycle CO2 reduction (not in the specification):")
    extra["lifecycle"] = {}
    for red in cfg.SAF_LIFECYCLE_CO2_REDUCTION_SENSITIVITY:
        s = imp.saf_balance_lifecycle_co2(val_bau, val_saf, red)
        extra["lifecycle"][red] = s
        line = (f"    {100 * red:3.0f} %: avoided {s['avoided_damages_usd'] / 1e6:+.3f}, "
                f"net balance {s['net_benefit_usd'] / 1e6:+.3f} M USD/yr")
        if "impacts_sens" in extra:
            # combined: life-cycle CO2 credit AND contrails at the sensitivity level
            sc = imp.saf_balance_lifecycle_co2(extra["impacts_sens"]["BAU"]["valuation"],
                                               extra["impacts_sens"]["SAF"]["valuation"], red)
            extra.setdefault("lifecycle_sens", {})[red] = sc
            line += (f" | with contrails at {cfg.COCIP_SENSITIVITY_HPA:g} hPa: avoided "
                     f"{sc['avoided_damages_usd'] / 1e6:+.3f}, net balance "
                     f"{sc['net_benefit_usd'] / 1e6:+.3f}")
        print(line)

    write_numerical(os.path.join(out_dir, "numerical.dat"), label, mission, results, extra)
    print(f"\n  Written: {out_dir}/numerical.dat, Fuelburn.png, Ozone.png, PM.png, "
          f"contrails_monthly.png, contrails_hist.png, damages_bau_saf.png, fuel_grid_3d.npz"
          + (", contrails_cocip_vs_files.png, contrails_saf_monte_carlo.png, contrails_altitude.png"
             if "contrails_sens" in extra else ""))


def main():
    if len(sys.argv) != 2:
        sys.exit("Usage: python main.py path/to/data")
    data_dir = sys.argv[1]
    run(data_dir, "Results_Basic", cfg.METHODS_BASIC, "Basic methods")
    if cfg.METHODS_ADVANCED is None:
        print("\nAdvanced method not configured yet (config.METHODS_ADVANCED = None): skipped.")
    else:
        run(data_dir, "Results_Advanced", cfg.METHODS_ADVANCED, "Advanced method")


if __name__ == "__main__":
    main()
