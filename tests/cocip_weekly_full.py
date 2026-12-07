"""
Full advanced method on the weekly sample: 52 flights LAX -> JMK (1 Jan 2019 +
7k days, departure 01:00 UTC as in the LONG_MM.npz files), CoCiP at
    250 hPa (FL340, about the altitude of the pre-computed LONG files),
    225, 200, 180 hPa and 163.7 hPa (set-1 cruise level of the G650ER),
BAU / SAF (nvPM -50 %) x humidity scaling (reference / none): 20 runs per flight.

Why 52 and not 365 flights: the met of one flight (35 h, 6 variables, 150-300 hPa
over the North Atlantic domain) means ~20 GB read from ARCO-ERA5 (~13 min), and
the CDS queue held each request 8-12 h; a full year was out of reach in the time
available. One flight every 7 days covers every season (always a Tuesday, which
does not matter for the weather); only 2 of the 52 fall on a 15th.

Met, the same 6 variables (t, q, u, v, w, ciwc) and 6 levels (150-300 hPa) for
every flight, so the sample is homogeneous:
    - 15th of the month: grouped CDS files (tests/cds_batch_requests.py) + 300 hPa,
      z and cc dropped (they change EF by < 0.1 %, tests/cocip_check_optional_vars.py)
    - other dates: ARCO-ERA5 files era5_arco6_*.nc (tests/arco_weekly_download.py)
Met covers arrival + 20 h (CoCiP max_age) on every flight.

Output: data_advanced/cocip_weekly_full.csv (one row per flight, level and case).
Saved after each flight; computed flights are skipped, flights without met are
skipped with a message, so the script can be rerun while the downloads go on.
Usage: python tests/cocip_weekly_full.py data
"""
import os
import warnings
import sys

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

LEVELS_HPA = [250.0, 225.0, 200.0, 180.0, 163.7]          # cruise levels tested
MET_LEVELS = [150, 175, 200, 225, 250, 300]               # met levels kept
PL_KEEP = ["t", "q", "u", "v", "w", "ciwc"]
OUT = os.path.join(cf.ROOT, "data_advanced", "cocip_weekly_full.csv")
# "no humidity scaling" warning: expected for the humidity=none cases
warnings.filterwarnings("ignore", message="Met data appears to have originated from ECMWF")


def load_met_full(t_start, t_end):
    _, times = cf.hours_by_day(t_start, t_end)
    if t_start.day == 15:
        _, _, info = cf.load_met(t_start, t_end, with_300=True)
        ds_pl, ds_sl = info["ds_pl"][PL_KEEP], info["ds_sl"]
    else:
        pl = os.path.join(MET_CACHE, f"era5_arco6_pl_{t_start:%Y-%m-%d}.nc")
        sl = os.path.join(MET_CACHE, f"era5_arco6_sl_{t_start:%Y-%m-%d}.nc")
        if not os.path.exists(pl):
            raise FileNotFoundError(pl)
        ds_pl = cf._time_slice(xr.open_dataset(pl, engine="netcdf4"), times[0], times[-1])[PL_KEEP]
        ds_sl = cf._time_slice(xr.open_dataset(sl, engine="netcdf4"), times[0], times[-1])
    ds_pl = ds_pl.sel(pressure_level=MET_LEVELS).sortby("pressure_level")
    for ds in (ds_pl, ds_sl):
        n = ds.sizes["valid_time"]
        if n != len(times) or not np.all(np.diff(ds.valid_time.values) == np.timedelta64(1, "h")):
            raise ValueError(f"{t_start:%Y-%m-%d}: {n} hourly steps, {len(times)} needed")
    tl = (times[0].to_pydatetime(), times[-1].to_pydatetime())
    met = ERA5(time=tl, variables=Cocip.met_variables, pressure_levels=MET_LEVELS,
               cachestore=None).open_metdataset(dataset=ds_pl)
    rad = ERA5(time=tl, variables=Cocip.rad_variables, cachestore=None).open_metdataset(dataset=ds_sl)
    return met, rad


def main(data_dir):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = pd.read_csv(OUT).to_dict("records") if os.path.exists(OUT) else []
    done = {r["date"] for r in rows}
    missing = []
    for d in FLIGHT_DATES:
        if f"{d:%Y-%m-%d}" in done:
            continue
        bau, info = cf.build_flight(data_dir, month=d.month, day=d.day)
        saf, _ = cf.build_flight(data_dir, cfg.SCENARIOS["SAF"]["nvPM_factor"], month=d.month, day=d.day)
        met_end = info["t_end"] + max_age
        try:
            met, rad = load_met_full(info["t0"], met_end)
        except FileNotFoundError:
            missing.append(f"{d:%Y-%m-%d}")
            continue
        for p in LEVELS_HPA:
            for scen, fl0 in (("BAU", bau), ("SAF", saf)):
                fl = fl0.copy()
                fl.update(altitude=np.full(len(fl), units.pl_to_m(p)))
                for hs_label, scaling in (("ref", hs), ("none", None)):
                    r = cf.run_cocip(met, rad, fl, scaling)
                    r.update(date=f"{d:%Y-%m-%d}", month=d.month, day=d.day,
                             pressure_hPa=p, altitude_m=units.pl_to_m(p), scenario=scen,
                             humidity_scaling=hs_label,
                             met_source="CDS" if d.day == 15 else "ARCO",
                             met_end_h_after_arrival=max_age / pd.Timedelta(hours=1),
                             file_ef_J=info["file_ef_J"])
                    rows.append(r)
        sub = pd.DataFrame(rows).query("date == @d.strftime('%Y-%m-%d') and scenario == 'BAU' "
                                       "and humidity_scaling == 'ref'")
        print(f"{d:%Y-%m-%d} EF BAU ref by level: "
              + ", ".join(f"{p:g}: {e:+.2e}" for p, e in zip(sub.pressure_hPa, sub.ef_total_J))
              + f" | file {info['file_ef_J']:+.2e}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    n_done = len({r["date"] for r in rows})
    print(f"{n_done}/{len(FLIGHT_DATES)} flights in {OUT}"
          + (f"; met missing for {len(missing)}: {missing[0]} ... {missing[-1]}" if missing else ""))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
