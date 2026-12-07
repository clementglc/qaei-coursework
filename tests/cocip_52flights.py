"""
CoCiP on the weekly sample: 52 flights LAX -> JMK (1 Jan 2019 + 7k days, departure
01:00 UTC as in the LONG_MM.npz files), at the set-1 cruise level (163.7 hPa).
Cases per flight: BAU / SAF (nvPM -50 %) x humidity scaling (reference / none).

Met: files of tests/cds_weekly_requests.py (150-200 hPa, 6 required variables),
or the same fields from ARCO-ERA5 (tests/arco_weekly_download.py); flights on the 15th use
the grouped files of tests/cds_batch_requests.py.
Output: data_advanced/cocip_52flights_results.csv (one row per flight and case,
with the pre-computed ef of the same day for comparison). Saved after each
flight; already computed flights are skipped on restart.

Usage: python tests/cocip_52flights.py data
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
import config as cfg  # noqa: E402
from cds_weekly_requests import FLIGHT_DATES, MET_CACHE  # noqa: E402
from pycontrails.datalib.ecmwf import ERA5  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)
from pycontrails.physics import units  # noqa: E402

CRUISE_HPA = 163.7
OUT = os.path.join(cf.ROOT, "data_advanced", "cocip_52flights_results.csv")


# Same met for every weekly flight: the 6 variables CoCiP requires, 150-200 hPa
# (the regrouped requests of cds_weekly_requests.py; January's files have more
# and are subset). The 15th flights (grouped files) keep z and cc: see the
# geopotential check in the README.
PL_KEEP = ["t", "q", "u", "v", "w", "ciwc"]
LEVELS_KEEP = [150, 175, 200]


def _open(name, t0, t1):
    ds = xr.open_dataset(os.path.join(MET_CACHE, f"era5_{name}.nc"), engine="netcdf4")
    return cf._time_slice(ds, t0, t1)


def _pl_file(day, is_d1):
    if day.month == 1:
        return f"wk_pl_{'D1' if is_d1 else 'D'}_{day:%Y-%m}"
    return f"wk_pl_{day:%Y-%m}"


def load_met_weekly(t_start, t_end):
    """Met from D 01:00 to the last hour needed on D+1, from the weekly files."""
    if t_start.day == 15:
        return cf.load_met(t_start, t_end)[:2]
    _, times = cf.hours_by_day(t_start, t_end)
    t0, t1 = times[0], times[-1]
    d1 = t_start + pd.Timedelta(days=1)
    arco = os.path.join(MET_CACHE, f"era5_arco_pl_{t_start:%Y-%m-%d}.nc")
    if os.path.exists(arco):           # ARCO-ERA5 copy (tests/arco_weekly_download.py)
        ds_pl = _open(f"arco_pl_{t_start:%Y-%m-%d}", t0, t1)[PL_KEEP].sel(pressure_level=LEVELS_KEEP)
        ds_sl = _open(f"arco_sl_{t_start:%Y-%m-%d}", t0, t1)
        return _to_met(ds_pl, ds_sl, times)
    parts = []
    for name in dict.fromkeys([_pl_file(t_start, False), _pl_file(d1, True)]):
        ds = _open(name, t0, t1)
        parts.append(ds[PL_KEEP].sel(pressure_level=LEVELS_KEEP))
    ds_pl = xr.concat(parts, dim="valid_time").sortby("valid_time")
    ds_pl = ds_pl.drop_duplicates("valid_time")
    sl_names = sorted({f"wk_sl_{t_start:%Y-%m}", f"wk_sl_{d1:%Y-%m}"})
    ds_sl = xr.concat([_open(n, t0, t1) for n in sl_names], dim="valid_time").sortby("valid_time")
    ds_sl = ds_sl.drop_duplicates("valid_time")
    return _to_met(ds_pl, ds_sl, times)


def _to_met(ds_pl, ds_sl, times):
    for ds in (ds_pl, ds_sl):
        n = ds.sizes["valid_time"]
        if n != len(times) or not np.all(np.diff(ds.valid_time.values) == np.timedelta64(1, "h")):
            raise ValueError(f"{times[0]:%Y-%m-%d}: {n} hourly steps, {len(times)} needed")
    tl = (times[0].to_pydatetime(), times[-1].to_pydatetime())
    met = ERA5(time=tl, variables=Cocip.met_variables,
               pressure_levels=LEVELS_KEEP, cachestore=None).open_metdataset(dataset=ds_pl)
    rad = ERA5(time=tl, variables=Cocip.rad_variables, cachestore=None).open_metdataset(dataset=ds_sl)
    return met, rad


def main(data_dir):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = pd.read_csv(OUT).to_dict("records") if os.path.exists(OUT) else []
    done = {r["date"] for r in rows}
    t_all = time.time()
    for d in FLIGHT_DATES:
        if f"{d:%Y-%m-%d}" in done:
            continue
        bau, info = cf.build_flight(data_dir, month=d.month, day=d.day)
        saf, _ = cf.build_flight(data_dir, cfg.SCENARIOS["SAF"]["nvPM_factor"], month=d.month, day=d.day)
        try:
            met, rad = load_met_weekly(info["t0"], info["t_end"] + max_age)
        except FileNotFoundError as e:                 # met not downloaded yet
            print(f"{d:%Y-%m-%d} skipped, met missing: {os.path.basename(str(e.filename or e))}")
            continue
        for scen, fl0 in (("BAU", bau), ("SAF", saf)):
            fl = fl0.copy()
            fl.update(altitude=np.full(len(fl), units.pl_to_m(CRUISE_HPA)))
            for hs_label, scaling in (("ref", hs), ("none", None)):
                r = cf.run_cocip(met, rad, fl, scaling)
                r.update(date=f"{d:%Y-%m-%d}", month=d.month, departure=str(info["t0"]),
                         pressure_hPa=CRUISE_HPA, scenario=scen, humidity_scaling=hs_label,
                         file_ef_J=info["file_ef_J"])
                rows.append(r)
                print(f"{d:%Y-%m-%d} {scen} {hs_label:4s} EF {r['ef_total_J']:+.3e} J, "
                      f"SAC {r['sac_km']:5.0f} km, lived {r['lived_km']:5.0f} km, "
                      f"{r['compute_s']:.0f} s | file ef {info['file_ef_J']:+.3e}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"done in {(time.time() - t_all) / 60:.1f} min -> {OUT}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
