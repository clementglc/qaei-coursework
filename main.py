"""
QAEI coursework -- annual climate and air-quality impacts of a fictional
airline (Gulfstream G650ER, LAX <-> JMK).

Usage:
    python main.py path/to/data

path/to/data must contain Emissions/, GC_Output/ and QAEI_Contrails/.
Runs every set with the basic methods into Results_Basic/, then (once an
advanced method is configured in config.METHODS_ADVANCED) into Results_Advanced/.

Implemented so far: set 1 (emissions).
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
    levels = ds["lev"].values[per_level > 0]
    print(f"  LONG.nc: NOx emitted on level(s) {list(levels)} "
          f"(config uses level {cfg.GC_CRUISE_LEVEL})")
    if list(levels) != [cfg.GC_CRUISE_LEVEL]:
        print("  WARNING: emission level differs from config.GC_CRUISE_LEVEL")
    footprint = (nox.sel(lev=cfg.GC_CRUISE_LEVEL) > 0).values
    ds.close()
    return footprint


# ---------------------------------------------------------------------------
# Set 1 -- emissions
# ---------------------------------------------------------------------------
def flight_emissions(mission, methods, eta=cfg.ETA_OVERALL):
    """Cruise fuel and emissions of ONE flight with the chosen methods."""
    fuel = em.cruise_fuel(mission, method=methods["cruise_fuel"], eta=eta)
    Wf = fuel / mission["time_s"] / cfg.N_ENGINES          # kg/s per engine
    EI_NOx, nox_details = em.NOx_EI(Wf, mission)
    EI_nvPM_mass, EI_nvPM_num = em.nvPM_EI(Wf, mission, method=methods["nvpm"])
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


def print_set1(mission, flight, lto, sensitivity):
    n = cfg.FLIGHTS_PER_YEAR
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
    print(f"  EI NOx: sea level {flight['EI_NOx_SL_g_kg']:.2f} -> cruise "
          f"{flight['EI_NOx_g_kg']:.2f} g/kg (as NO2)")
    print(f"  EI nvPM: {flight['EI_nvPM_mass_mg_kg']:.1f} mg/kg, "
          f"{flight['EI_nvPM_num_per_kg']:.3e} #/kg")
    rows = [("Fuel", "fuel_kg", "kg"), ("CO2", "CO2_kg", "kg"), ("H2O", "H2O_kg", "kg"),
            ("NOx (NO2)", "NOx_kg", "kg"), ("nvPM mass", "nvPM_mass_kg", "kg"),
            ("nvPM number", "nvPM_number", "#")]
    print(f"\n  {'Cruise only':<14}{'per flight':>14}{'per year':>14}")
    for label, key, unit in rows:
        print(f"  {label:<14}{flight[key]:>14.4g}{flight[key] * n:>14.4g} {unit}")
    print(f"\n  LTO cycle (not in numerical.dat): per cycle fuel {lto['total']['fuel_kg']:.1f} kg, "
          f"NOx {lto['total']['NOx_kg']:.2f} kg, nvPM {lto['total']['nvPM_mass_kg'] * 1e3:.2f} g, "
          f"{lto['total']['nvPM_number']:.3e} particles")
    for mode, f, nx in zip(cfg.LTO_MODES, lto["fuel_kg"], lto["NOx_kg"]):
        print(f"    {mode:<9} fuel {f:7.1f} kg  NOx {nx:6.3f} kg")
    print("\n  Sensitivity to eta (cruise, per flight):")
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


def write_numerical(path, label, mission, flight):
    n = cfg.FLIGHTS_PER_YEAR
    lines = [
        f"# QAEI coursework -- {label}",
        "# Gulfstream G650ER, LAX <-> JMK, "
        f"{n} flights per year, cruise only (LTO excluded)",
        "",
        "## Set 1 -- emissions (annual, cruise only)",
        f"annual_cruise_fuel_burn_kg = {flight['fuel_kg'] * n:.6e}",
        f"annual_cruise_CO2_kg = {flight['CO2_kg'] * n:.6e}",
        f"annual_cruise_H2O_kg = {flight['H2O_kg'] * n:.6e}",
        f"annual_cruise_NOx_kg_as_NO2 = {flight['NOx_kg'] * n:.6e}",
        f"annual_cruise_nvPM_mass_kg = {flight['nvPM_mass_kg'] * n:.6e}",
        f"annual_cruise_nvPM_number = {flight['nvPM_number'] * n:.6e}",
        "",
        "## Set 1 -- per flight / intermediate values",
        f"great_circle_distance_km = {mission['distance_m'] / 1e3:.2f}",
        f"cruise_altitude_m = {mission['altitude_m']:.0f}",
        f"cruise_time_h = {mission['time_s'] / 3600:.3f}",
        f"fuel_per_flight_kg = {flight['fuel_kg']:.1f}",
        f"cruise_EI_NOx_g_per_kg = {flight['EI_NOx_g_kg']:.3f}",
        f"cruise_EI_nvPM_mass_mg_per_kg = {flight['EI_nvPM_mass_mg_kg']:.2f}",
        f"cruise_EI_nvPM_number_per_kg = {flight['EI_nvPM_num_per_kg']:.4e}",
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

    flight = flight_emissions(mission, methods)
    sensitivity = [flight_emissions(mission, methods, eta=e) for e in cfg.ETA_SENSITIVITY]
    lto = em.calc_LTO()
    print_set1(mission, flight, lto, sensitivity)

    n_wp = int(np.ceil(mission["distance_m"] / 1e3 / cfg.WAYPOINT_SPACING_KM)) + 1
    lat, lon = em.calc_waypoints(*mission["origin"], *mission["destination"], n_wp)
    fuel_grid, lat_c, lon_c = em.grid_fuel(lat, lon, flight["fuel_kg"] * cfg.FLIGHTS_PER_YEAR)
    ours = fuel_grid > 0
    print(f"\n  Gridding: {n_wp} waypoints, {ours.sum()} cells with fuel; LONG.nc has "
          f"{footprint.sum()} cells, {np.sum(ours & footprint)} in common; "
          f"max latitude {lat.max():.1f} N")
    plot_fuelburn(fuel_grid, lat_c, lon_c, mission, os.path.join(out_dir, "Fuelburn.png"))
    write_numerical(os.path.join(out_dir, "numerical.dat"), label, mission, flight)
    print(f"  Written: {out_dir}/numerical.dat, {out_dir}/Fuelburn.png")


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
