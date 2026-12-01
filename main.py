"""
QAEI coursework -- annual climate and air-quality impacts of a fictional
airline (Gulfstream G650ER, LAX <-> JMK).

Usage (with the qaei conda environment ACTIVATED):
    python main.py path/to/data

path/to/data must contain Emissions/, GC_Output/ and QAEI_Contrails/.
Runs every set for every scenario (BAU, then SAF) with the basic methods into
Results_Basic/, then (once config.METHODS_ADVANCED is set) into Results_Advanced/.

Implemented so far: set 1 (emissions), set 2 (composition).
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
# Output
# ---------------------------------------------------------------------------
def write_numerical(path, label, mission, results):
    """results: {scenario: {"flight": ..., "composition": ...}}, BAU first."""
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

    write_numerical(os.path.join(out_dir, "numerical.dat"), label, mission, results)
    print(f"\n  Written: {out_dir}/numerical.dat, Fuelburn.png, Ozone.png, PM.png, fuel_grid_3d.npz")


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
