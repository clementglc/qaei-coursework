"""
ERA5 for the weekly CoCiP flights from the public ARCO-ERA5 copy on Google Cloud
(gs://gcp-public-data-arco-era5, pressure-level store full_37-1h-0p25deg),
instead of the CDS, whose queue held each request 8-12 h.

Same reanalysis as the CDS files (ERA5, 0.25 deg, hourly). Each zarr chunk holds
one hour of one variable on the whole globe (37 levels, ~100 MB compressed):
the script reads it over HTTPS, keeps the regional domain of the CDS files
(85N-20N, 140W-60E) and 150-300 hPa, and writes one file per flight with the
same names, units and layout as the CDS netCDF files:
    met_cache/era5_arco6_pl_YYYY-MM-DD.nc  (t, q, u, v, w, ciwc)
    met_cache/era5_arco6_sl_YYYY-MM-DD.nc  (tsr, ttr, J m**-2)
Hours: day D 01-23 and day D+1 00-11, as the CDS weekly requests.
Every weekly flight except the 15th (the 15th use the CDS files + 300 hPa).

Network: ~20 GB read per flight, ~1 GB kept.
Usage:
    python tests/arco_weekly_download.py --check   # compare with the CDS files of January
    python tests/arco_weekly_download.py           # all missing flights
"""
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_weekly_requests import FLIGHT_DATES, MET_CACHE  # noqa: E402

BASE = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
PL_VARS = {"t": "temperature", "q": "specific_humidity", "u": "u_component_of_wind",
           "v": "v_component_of_wind", "w": "vertical_velocity",
           "ciwc": "specific_cloud_ice_water_content"}
SL_VARS = {"tsr": "top_net_solar_radiation", "ttr": "top_net_thermal_radiation"}
# 150-300 hPa: met below every cruise level of the altitude sensitivity (250 hPa
# needs 300 hPa below it); the chunks hold all 37 levels, so this adds no download.
LEVELS = [300, 250, 225, 200, 175, 150]        # decreasing, as in the CDS files
LAT_N, LAT_S, LON_W, LON_E = 85.0, 20.0, -140.0, 60.0
T0 = pd.Timestamp("1900-01-01")                # ARCO time axis: hours since 1900-01-01
WORKERS = 8
# attributes copied from the CDS files (units drive CoCiP's radiation conversion)
TEMPLATE_PL = os.path.join(MET_CACHE, "era5_wk_pl_D_2019-01.nc")
TEMPLATE_SL = os.path.join(MET_CACHE, "era5_wk_sl_2019-01.nc")


def _get(url, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception:                                    # network hiccup: retry
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


def _meta(var):
    return json.loads(_get(f"{BASE}/{var}/.zarray"))


def _decode(var, key, meta):
    raw = _get(f"{BASE}/{var}/{key}")
    codec = numcodecs.get_codec(meta["compressor"]) if meta["compressor"] else None
    buf = codec.decode(raw) if codec else raw
    return np.frombuffer(buf, dtype=meta["dtype"]).reshape(meta["chunks"])


class Grid:
    """Coordinates of the ARCO store and the indices of the regional subset."""

    def __init__(self):
        self.level = _decode("level", "0", _meta("level"))
        lat = _decode("latitude", "0", _meta("latitude"))
        lon = _decode("longitude", "0", _meta("longitude"))
        self.ilev = [int(np.where(self.level == p)[0][0]) for p in LEVELS]
        self.ilat = np.where((lat <= LAT_N + 1e-3) & (lat >= LAT_S - 1e-3))[0]
        lon180 = np.where(lon >= 180, lon - 360, lon)
        sel = np.where((lon180 >= LON_W - 1e-3) & (lon180 <= LON_E + 1e-3))[0]
        self.ilon = sel[np.argsort(lon180[sel])]                 # -140 ... 60
        self.lat = lat[self.ilat].astype("float64")
        self.lon = lon180[self.ilon].astype("float64")
        self.meta = {v: _meta(v) for v in list(PL_VARS.values()) + list(SL_VARS.values())}
        tmeta = _meta("time")
        self.tchunk = tmeta["chunks"][0]

    def check_time(self, idx):
        """ARCO time value at index idx (hours since 1900-01-01)."""
        c = _decode("time", str(idx // self.tchunk), _meta("time"))
        return T0 + pd.Timedelta(hours=int(c[idx % self.tchunk]))


def fetch(grid, var, t):
    idx = int((t - T0) / pd.Timedelta(hours=1))
    if var in SL_VARS.values():
        a = _decode(var, f"{idx}.0.0", grid.meta[var])
        return a[0][np.ix_(grid.ilat, grid.ilon)]
    a = _decode(var, f"{idx}.0.0.0", grid.meta[var])
    return a[0][np.ix_(grid.ilev, grid.ilat, grid.ilon)]


def flight_hours(d):
    d1 = d + pd.Timedelta(days=1)
    return list(pd.date_range(d + pd.Timedelta(hours=1), d + pd.Timedelta(hours=23), freq="1h")) + \
        list(pd.date_range(d1, d1 + pd.Timedelta(hours=11), freq="1h"))


def build(grid, hours, pool):
    jobs = {(s, i): pool.submit(fetch, grid, name, t)
            for s, name in {**PL_VARS, **SL_VARS}.items() for i, t in enumerate(hours)}
    out = {s: np.stack([jobs[(s, i)].result() for i in range(len(hours))])
           for s in {**PL_VARS, **SL_VARS}}
    tpl = xr.open_dataset(TEMPLATE_PL)
    tsl = xr.open_dataset(TEMPLATE_SL)
    coords = {"valid_time": pd.DatetimeIndex(hours), "latitude": grid.lat, "longitude": grid.lon}
    pl = xr.Dataset({s: (("valid_time", "pressure_level", "latitude", "longitude"), out[s],
                         dict(tpl[s].attrs)) for s in PL_VARS},
                    coords={**coords, "pressure_level": np.array(LEVELS, dtype="float64")})
    pl["pressure_level"].attrs = dict(tpl["pressure_level"].attrs)
    sl = xr.Dataset({s: (("valid_time", "latitude", "longitude"), out[s], dict(tsl[s].attrs))
                     for s in SL_VARS}, coords=coords)
    for ds, t in ((pl, tpl), (sl, tsl)):
        ds.attrs = {"source": "ARCO-ERA5 (gs://gcp-public-data-arco-era5), regional subset",
                    "Conventions": "CF-1.7"}
        for c in ("latitude", "longitude", "valid_time"):
            ds[c].attrs = dict(t[c].attrs)
    return pl, sl


def check():
    """ARCO vs CDS on two hours of January (same variables, levels, grid)."""
    grid = Grid()
    hours = [pd.Timestamp("2019-01-01 12:00"), pd.Timestamp("2019-01-02 06:00")]
    print("ARCO time check:", [str(grid.check_time(int((t - T0) / pd.Timedelta(hours=1))))
                               for t in hours])
    with ThreadPoolExecutor(WORKERS) as pool:
        pl, sl = build(grid, hours, pool)
    cds_pl = xr.concat([xr.open_dataset(os.path.join(MET_CACHE, f)) for f in
                        ("era5_wk_pl_D_2019-01.nc", "era5_wk_pl_D1_2019-01.nc")], "valid_time")
    cds_sl = xr.open_dataset(TEMPLATE_SL)
    for s in PL_VARS:
        a = pl[s].sel(pressure_level=[200.0, 175.0, 150.0])
        b = cds_pl[s].sel(valid_time=hours, pressure_level=[200.0, 175.0, 150.0])
        print(f"{s:5s} max |ARCO - CDS| {float(np.abs(a.values - b.values).max()):.3e}, "
              f"CDS range {float(b.min()):.3e} .. {float(b.max()):.3e}")
    for s in SL_VARS:
        a, b = sl[s], cds_sl[s].sel(valid_time=hours)
        print(f"{s:5s} max |ARCO - CDS| {float(np.abs(a.values - b.values).max()):.3e}, "
              f"CDS range {float(b.min()):.3e} .. {float(b.max()):.3e}")


def cds_month_done(month):
    if month == 1:
        return True
    return os.path.exists(os.path.join(MET_CACHE, f"era5_wk_pl_2019-{month:02d}.nc"))


def main():
    grid = Grid()
    todo = [d for d in FLIGHT_DATES if d.day != 15]
    with ThreadPoolExecutor(WORKERS) as pool:
        for d in todo:
            pl_path = os.path.join(MET_CACHE, f"era5_arco6_pl_{d:%Y-%m-%d}.nc")
            sl_path = os.path.join(MET_CACHE, f"era5_arco6_sl_{d:%Y-%m-%d}.nc")
            if os.path.exists(pl_path):
                continue
            t0 = time.time()
            pl, sl = build(grid, flight_hours(d), pool)
            pl.to_netcdf(pl_path + ".part")
            sl.to_netcdf(sl_path + ".part")
            os.replace(sl_path + ".part", sl_path)
            os.replace(pl_path + ".part", pl_path)
            print(time.strftime("%H:%M"), f"{d:%Y-%m-%d}: {time.time() - t0:.0f} s", flush=True)
    print("ARCO downloads finished")


if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
