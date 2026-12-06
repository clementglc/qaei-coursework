"""
Feasibility test of CoCiP (pycontrails) on ONE flight -- candidate advanced
method for set 3. Does not touch the basic model.

Flight: LAX -> JMK, 15 January 2019, departure 01:00 UTC (as in
data/QAEI_Contrails/LONG_01.npz), waypoints from that file, set-1 cruise
altitude, speed, mass, fuel flow and nvPM number EI. Run in BAU and with
nvPM -50 % (SAF), each with and without the ERA5 humidity scaling.

Humidity scaling: ExponentialBoostLatitudeCorrectionHumidityScaling (pycontrails
0.66.1) is the REFERENCE; no scaling (CoCiP default) is kept for the
uncertainty analysis. Its docstring describes it as an ERA5 HRES vs IAGOS
latitude-dependent correction "tuned for global application", an extension of
Teoh et al. (2022) (citation key teohAviationContrailClimate2022) that "has
not yet been peer-reviewed/published".

Meteorology: ERA5 reanalysis from the Copernicus CDS (needs ~/.cdsapirc with a
personal key), requested directly with cdsapi on a regional AREA instead of
the global grid that pycontrails' ERA5 datalib downloads:
  - pressure levels 150-250 hPa: t, q, u, v, w, ciwc, z, cc
  - single levels: tsr, ttr (top net solar / thermal radiation)
Files are cached in met_cache/ (git-ignored) and loaded through
ERA5(...).open_metdataset(dataset=ds), i.e. the same preprocessing and the same
metadata (provider ECMWF, dataset ERA5, product reanalysis) as a pycontrails
download. With that metadata and units "J m**-2", CoCiP itself converts the
hourly accumulations to W m-2 (divides by 3600 s,
cocip._rad_accumulation_to_average_instantaneous) and shifts the radiation
time by -30 min (cocip.process_rad); this is checked below.

Usage (qaei environment activated, from the project root):
    python tests/cocip_feasibility.py data
"""

import argparse
import os
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd
import xarray as xr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import config as cfg          # noqa: E402
import emissions as em        # noqa: E402

from pycontrails import Flight                                   # noqa: E402
from pycontrails.datalib.ecmwf import ERA5                       # noqa: E402
from pycontrails.models.cocip import Cocip                       # noqa: E402
from pycontrails.models.humidity_scaling import (                # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)

DAY = datetime(2019, 1, 15)
PRESSURE_LEVELS = [250, 225, 200, 175, 150]     # hPa; cruise is 163.7 hPa
# Regional domain [N, W, S, E]: waypoints span 33.9-66.6 N, 118.4 W-25.3 E.
# Margins for ~20 h of contrail advection (westerlies of 50-80 m/s can carry a
# contrail 40-65 deg of longitude east at 37 N) -> large eastern margin.
AREA = [85, -140, 20, 60]
GRID = 0.25
AIRCRAFT_TYPE = "GLF6"            # ICAO designator of the G650 (label only, no performance model)
ENGINE_UID = "01P11BR016"         # BR725 A1-12, ICAO EDB
MET_CACHE = os.path.join(ROOT, "met_cache")


def file_size_mb(paths):
    return sum(os.path.getsize(p) for p in paths) / 1e6


# ---------------------------------------------------------------------------
# Flight
# ---------------------------------------------------------------------------
def build_flight(data_dir, nvpm_factor=1.0, month=DAY.month, day=DAY.day):
    """LAX -> JMK flight on the LONG_MM.npz waypoints with set-1 performance,
    departing at the time given in that file for this day (01:00 UTC)."""
    npz = np.load(os.path.join(data_dir, "QAEI_Contrails", f"LONG_{month:02d}.npz"))
    lon, lat = npz["waypoints"][:, 0], npz["waypoints"][:, 1]
    t0 = pd.Timestamp(npz["time"][day - 1])
    assert t0.month == month and t0.day == day, t0

    mission = em.cruise_mission()
    fuel = em.cruise_fuel(mission, method="breguet")
    Wf = fuel / mission["time_s"] / cfg.N_ENGINES               # per engine
    _, nvpm_ei_n = em.nvPM_EI(Wf, mission)

    # time along the path at constant true airspeed (winds ignored for timing)
    seg = em.great_circle_distance(lat[:-1], lon[:-1], lat[1:], lon[1:])
    s = np.concatenate([[0.0], np.cumsum(seg)])
    t_s = s / mission["V_m_s"]
    m_start = cfg.MASS_END_OF_CRUISE_KG + fuel
    mass = m_start - fuel * t_s / t_s[-1]                       # constant fuel flow
    n = len(lon)
    fl = Flight(
        data={
            "longitude": lon, "latitude": lat,
            "altitude": np.full(n, mission["altitude_m"]),
            "time": t0 + pd.to_timedelta(t_s, unit="s"),
            "aircraft_mass": mass,
            "fuel_flow": np.full(n, Wf * cfg.N_ENGINES),        # kg/s, all engines
            "engine_efficiency": np.full(n, cfg.ETA_OVERALL),
            "nvpm_ei_n": np.full(n, nvpm_ei_n * nvpm_factor),
            "true_airspeed": np.full(n, mission["V_m_s"]),
        },
        attrs={"flight_id": f"LAX-JMK-{t0:%Y%m%d}", "aircraft_type": AIRCRAFT_TYPE,
               "engine_uid": ENGINE_UID, "wingspan": 30.35, "n_engine": cfg.N_ENGINES},
    )
    info = {"t0": t0, "t_end": t0 + pd.Timedelta(seconds=t_s[-1]), "fuel_kg": fuel,
            "nvpm_ei_n": nvpm_ei_n * nvpm_factor, "distance_km": s[-1] / 1e3,
            "file_distance_km": float(npz["distance_in_km"]),
            "file_ef_J": float(npz["ef"][day - 1])}
    return fl, info


# ---------------------------------------------------------------------------
# Meteorology: regional CDS requests
# ---------------------------------------------------------------------------
def hours_by_day(t_start, t_end):
    """Hourly timesteps covering [t_start, t_end], grouped by date."""
    times = pd.date_range(t_start.floor("h"), t_end.ceil("h"), freq="1h")
    return {d: [t.strftime("%H:%M") for t in grp] for d, grp in
            pd.Series(times).groupby(pd.Series(times).dt.strftime("%Y-%m-%d"))}, times


def cds_download(client, dataset, variables, date, hours, levels, path):
    """One regional CDS request (skipped if the file is already cached)."""
    if os.path.exists(path):
        return 0.0, True
    req = {"product_type": ["reanalysis"], "variable": variables, "date": date,
           "time": hours, "area": AREA, "grid": [GRID, GRID],
           "data_format": "netcdf", "download_format": "unarchived"}
    if levels is not None:
        req["pressure_level"] = [str(p) for p in levels]
    t0 = time.time()
    client.retrieve(dataset, req, path + ".part")
    os.replace(path + ".part", path)
    return time.time() - t0, False


def grouped_files(month):
    """Files from tests/cds_batch_requests.py (15-16 of each month, 00-23 h):
    pressure levels in 2-month files, single levels in one 12-month file."""
    m0 = month if month % 2 else month - 1
    pl = os.path.join(MET_CACHE, f"era5_pl_2019_m{m0:02d}-{m0 + 1:02d}_d15-16.nc")
    sl = os.path.join(MET_CACHE, "era5_sl_2019_m01-12_d15-16.nc")
    return pl, sl


PL300_FILE = os.path.join(MET_CACHE, "era5_pl300_2019_m01-12_d15-16.nc")


def _time_slice(ds, t0, t1):
    tname = "valid_time" if "valid_time" in ds.dims else "time"
    return ds.sel({tname: slice(t0, t1)})


def load_met(t_start, t_end, with_300=False):
    """with_300: add the 300 hPa level (era5_pl300_*.nc, grouped files only), needed
    to run CoCiP at or just above 250 hPa: the wake-vortex step reads the met a few
    hundred metres below the flight level, NaN outside the domain -> no contrail."""
    os.makedirs(MET_CACHE, exist_ok=True)
    days, times = hours_by_day(t_start, t_end)
    tlims = (times[0].to_pydatetime(), times[-1].to_pydatetime())
    levels = PRESSURE_LEVELS + [300] if with_300 else PRESSURE_LEVELS
    era5_pl = ERA5(time=tlims, variables=Cocip.met_variables + Cocip.optional_met_variables,
                   pressure_levels=levels, cachestore=None)
    era5_sl = ERA5(time=tlims, variables=Cocip.rad_variables, cachestore=None)

    # Preferred source: the grouped files already downloaded (no CDS request)
    pl_file, sl_file = grouped_files(t_start.month)
    if with_300 and not os.path.exists(PL300_FILE):
        raise FileNotFoundError(f"{PL300_FILE} missing: run tests/cds_batch_requests.py --sequential")
    if os.path.exists(pl_file) and os.path.exists(sl_file):
        print(f"  using grouped files {os.path.basename(pl_file)}, {os.path.basename(sl_file)}"
              + (f", {os.path.basename(PL300_FILE)}" if with_300 else ""))
        ds_pl = _time_slice(xr.open_dataset(pl_file, engine="netcdf4"), times[0], times[-1])
        if with_300:
            ds_300 = _time_slice(xr.open_dataset(PL300_FILE, engine="netcdf4"), times[0], times[-1])
            ds_pl = xr.concat([ds_pl, ds_300], dim="pressure_level").sortby("pressure_level")
        ds_sl = _time_slice(xr.open_dataset(sl_file, engine="netcdf4"), times[0], times[-1])
        tname = "valid_time" if "valid_time" in ds_pl.dims else "time"
        if ds_pl.sizes[tname] != len(times) or ds_sl.sizes[tname] != len(times):
            raise ValueError(f"grouped files have {ds_pl.sizes[tname]} / {ds_sl.sizes[tname]} "
                             f"timesteps, {len(times)} needed")
        met = era5_pl.open_metdataset(dataset=ds_pl)
        rad = era5_sl.open_metdataset(dataset=ds_sl)
        return met, rad, {"pl_files": [pl_file], "sl_files": [sl_file], "log": [],
                          "n_hours": len(times), "ds_pl": ds_pl, "ds_sl": ds_sl}

    # Fallback: one regional CDS request per day (slow when the CDS queue is full)
    import cdsapi
    client = cdsapi.Client()
    area_tag = "_".join(str(a) for a in AREA)
    pl_files, sl_files, log = [], [], []
    for date, hrs in days.items():
        for kind, era5, dataset, levels, files in (
                ("pl", era5_pl, "reanalysis-era5-pressure-levels", PRESSURE_LEVELS, pl_files),
                ("sl", era5_sl, "reanalysis-era5-single-levels", None, sl_files)):
            path = os.path.join(MET_CACHE, f"era5_{kind}_{date}_{hrs[0][:2]}-{hrs[-1][:2]}h_{area_tag}.nc")
            dt, cached = cds_download(client, dataset, era5.variable_shortnames, date, hrs,
                                      levels, path)
            files.append(path)
            log.append((kind, date, len(hrs), dt, cached, os.path.getsize(path) / 1e6))
            print(f"  CDS {kind} {date} {len(hrs):2d} h: "
                  f"{'cached' if cached else f'{dt:.0f} s'}, {log[-1][-1]:.1f} MB", flush=True)

    ds_pl = xr.open_mfdataset(pl_files, engine="netcdf4")
    ds_sl = xr.open_mfdataset(sl_files, engine="netcdf4")
    met = era5_pl.open_metdataset(dataset=ds_pl)
    rad = era5_sl.open_metdataset(dataset=ds_sl)
    return met, rad, {"pl_files": pl_files, "sl_files": sl_files, "log": log,
                      "n_hours": len(times), "ds_pl": ds_pl, "ds_sl": ds_sl}


def check_radiation(rad, ds_sl):
    """Units/metadata that trigger CoCiP's J m-2 -> W m-2 conversion, and the
    resulting mean values (should be O(100) W m-2, not O(1e5) J m-2)."""
    print(f"  rad attrs: provider={rad.provider_attr}, dataset={rad.dataset_attr}, "
          f"product={rad.product_attr}")
    for name in ("top_net_solar_radiation", "top_net_thermal_radiation"):
        u = rad[name].attrs.get("units")
        raw = rad[name].data.values
        print(f"  {name}: units '{u}', raw range [{np.nanmin(raw):.3e}, {np.nanmax(raw):.3e}] "
              f"-> /3600 s = [{np.nanmin(raw) / 3600:.1f}, {np.nanmax(raw) / 3600:.1f}] W m-2")
    if "J m**-2" not in {rad[n].attrs.get("units") for n in ("top_net_solar_radiation",
                                                           "top_net_thermal_radiation")}:
        print("  WARNING: units are not 'J m**-2' -> CoCiP would NOT convert accumulations")


# ---------------------------------------------------------------------------
# CoCiP
# ---------------------------------------------------------------------------
def run_cocip(met, rad, flight, humidity_scaling):
    cocip = Cocip(met=met, rad=rad, process_emissions=False,
                  humidity_scaling=humidity_scaling)
    t0 = time.time()
    out = cocip.eval(source=flight)
    dt = time.time() - t0
    df = out.dataframe
    seg_len = out.segment_length()                     # m, NaN on the last waypoint
    persistent = df["persistent_1"].fillna(0).to_numpy() > 0 if "persistent_1" in df else \
        np.zeros(len(df), bool)
    sac = df["sac"].fillna(0).to_numpy() > 0 if "sac" in df else np.zeros(len(df), bool)
    ef = df["ef"].fillna(0.0).to_numpy()
    # NB: pycontrails "persistent_1" only means that ice survives the wake-vortex
    # phase (iwc_1 > 0, any RHi > 0, contrail_properties.initial_persistent);
    # contrails that then live at least one 30-min step have contrail_age > 0.
    lived = (df["contrail_age"] > pd.Timedelta(0)).to_numpy() if "contrail_age" in df else \
        np.zeros(len(df), bool)
    c = cocip.contrail
    edge = None
    if c is not None and len(c):
        tol = 1.0
        edge = int(((c["latitude"] >= AREA[0] - tol) | (c["longitude"] <= AREA[1] + tol)
                    | (c["latitude"] <= AREA[2] + tol) | (c["longitude"] >= AREA[3] - tol)).sum())
    return {
        "compute_s": dt,
        "ef_total_J": float(ef.sum()),
        "sac_km": float(np.nansum(seg_len[sac]) / 1e3),
        "persistent_km": float(np.nansum(seg_len[persistent]) / 1e3),   # survives wake vortex
        "lived_km": float(np.nansum(seg_len[lived]) / 1e3),             # contrail_age > 0
        "max_age_h": float(c["age"].max() / np.timedelta64(1, "h")) if c is not None and len(c)
        and "age" in c else 0.0,
        "contrail_lon_range": (float(c["longitude"].min()), float(c["longitude"].max()))
        if c is not None and len(c) else None,
        "contrail_lat_range": (float(c["latitude"].min()), float(c["latitude"].max()))
        if c is not None and len(c) else None,
        "contrail_points_near_domain_edge": edge,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    args = ap.parse_args()

    flight, info = build_flight(args.data_dir)
    flight_saf, _ = build_flight(args.data_dir, nvpm_factor=cfg.SCENARIOS["SAF"]["nvPM_factor"])
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    print(f"Flight {info['t0']} -> {info['t_end']} UTC, {len(flight)} waypoints, "
          f"{info['distance_km']:,.1f} km, fuel {info['fuel_kg']:,.0f} kg, "
          f"nvPM EI {info['nvpm_ei_n']:.3e} #/kg; CoCiP max_age {max_age}")

    print(f"Met download, area {AREA} (N, W, S, E), grid {GRID} deg, levels {PRESSURE_LEVELS} hPa")
    t0 = time.time()
    met, rad, m = load_met(info["t0"], info["t_end"] + max_age)
    t_dl = time.time() - t0
    pl_mb, sl_mb = file_size_mb(m["pl_files"]), file_size_mb(m["sl_files"])
    n_area = m["ds_pl"].sizes["latitude"] * m["ds_pl"].sizes["longitude"]
    ratio = (721 * 1440) / n_area
    print(f"  {m['n_hours']} hourly steps; pressure levels {pl_mb:.0f} MB, single levels "
          f"{sl_mb:.0f} MB, total {pl_mb + sl_mb:.0f} MB in {t_dl:.0f} s (incl. CDS queue)")
    print(f"  grid {m['ds_pl'].sizes['latitude']} x {m['ds_pl'].sizes['longitude']} points = "
          f"{100 / ratio:.1f} % of the global 721 x 1440 grid -> global equivalent "
          f"~{(pl_mb + sl_mb) * ratio / 1e3:.1f} GB (scaled by grid points, not downloaded)")
    check_radiation(rad, m["ds_sl"])

    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    rows = []
    for label, fl in (("BAU", flight), ("SAF nvPM -50 %", flight_saf)):
        for hs_label, scaling in (("ERA5 RHi scaling (ref)", hs), ("no RHi scaling", None)):
            r = run_cocip(met, rad, fl, scaling)
            r.update(case=label, humidity=hs_label)
            rows.append(r)
            print(f"  {label:<15} {hs_label:<23} EF {r['ef_total_J']:+.3e} J, "
                  f"SAC {r['sac_km']:,.0f} km, persistent {r['persistent_km']:,.0f} km, "
                  f"max age {r['max_age_h']:.1f} h, compute {r['compute_s']:.0f} s; "
                  f"contrail lon {r['contrail_lon_range']}, lat {r['contrail_lat_range']}, "
                  f"points near domain edge {r['contrail_points_near_domain_edge']}", flush=True)
    print(f"Pre-computed LONG_01.npz ef for {DAY:%d %b %Y}: {info['file_ef_J']:+.3e} J")
    pd.DataFrame(rows).to_csv(os.path.join(ROOT, "tests", "cocip_feasibility_results.csv"),
                              index=False)


if __name__ == "__main__":
    main()
