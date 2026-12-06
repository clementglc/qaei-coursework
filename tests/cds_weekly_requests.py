"""ERA5 requests for the weekly CoCiP sample: 52 flights LAX -> JMK, one per week
of 2019 (1 Jan + 7k, k = 0..51, all Tuesdays), departure 01:00 UTC as in the
LONG_MM.npz files.

Each flight needs the met from departure (D 01:00) to the end of the longest
contrail life (arrival 13:01 + Cocip max_age 20 h = D+1 09:01). Requests:
  - pressure levels, day D, 01-23 h, one request per month
  - pressure levels, day D+1, 00-11 h, one request per month (grouped by the
    month of D+1)
  - single levels (top net solar / thermal radiation), D and D+1, 00-23 h,
    one request per month
Levels 150-225 hPa only: enough for the set-1 cruise level (163.7 hPa, 2 km of
met below it for the wake-vortex step). Flights on the 15th already have their
met (tests/cds_batch_requests.py) and are skipped here.
The CDS accepts one queued request per dataset: each dataset is a sequential
chain. Safe to restart (downloaded files and job IDs are reused).

Usage:
    python tests/cds_weekly_requests.py --cost
    python tests/cds_weekly_requests.py --sequential
"""
import json
import os
import sys
import threading
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cds_batch_requests import AREA, GRID, MET_CACHE, PL_VARS, SL_VARS, log, make_client  # noqa: E402

JOBS_FILE = os.path.join(MET_CACHE, "cds_weekly_jobs.json")
LEVELS = ["150", "175", "200", "225"]
FLIGHT_DATES = pd.date_range("2019-01-01", periods=52, freq="7D")
HOURS_D = [f"{h:02d}:00" for h in range(1, 24)]
HOURS_D1 = [f"{h:02d}:00" for h in range(0, 12)]
HOURS_ALL = [f"{h:02d}:00" for h in range(24)]
RETRY_S = 900
POLL_S = 60


def dates_to_download():
    d = [t for t in FLIGHT_DATES if t.day != 15]
    return d, [t + pd.Timedelta(days=1) for t in d]


def _req(variables, month, days, hours, levels=None):
    r = {"product_type": ["reanalysis"], "variable": variables, "year": ["2019"],
         "month": [f"{month:02d}"], "day": sorted({f"{x:02d}" for x in days}), "time": hours,
         "area": AREA, "grid": GRID, "data_format": "netcdf", "download_format": "unarchived"}
    if levels:
        r["pressure_level"] = levels
    return r


# Regrouped on 2026-12-06: the CDS queue held each pressure-level request 4-12 h,
# so 23 sequential requests would not finish before the deadline. From February
# on, one request per month covers D and D+1 (00-23 h), with 3 levels and the 6
# variables CoCiP requires (geopotential and cloud cover are optional): 4 320
# fields at most, cost <= 51 840. January keeps its two original requests (one
# already downloaded, one already queued): 4 levels, 8 variables.
LEVELS_GROUPED = ["150", "175", "200"]
PL_VARS_REQUIRED = [v for v in PL_VARS if v not in ("geopotential", "fraction_of_cloud_cover")]


def build_requests():
    """name -> (dataset, request)"""
    d0, d1 = dates_to_download()
    reqs = {}
    for m in range(1, 13):
        days0 = [t.day for t in d0 if t.month == m]
        days1 = [t.day for t in d1 if t.month == m]
        if m == 1:
            reqs["wk_pl_D_2019-01"] = ("reanalysis-era5-pressure-levels",
                                       _req(PL_VARS, m, days0, HOURS_D, LEVELS))
            reqs["wk_pl_D1_2019-01"] = ("reanalysis-era5-pressure-levels",
                                        _req(PL_VARS, m, days1, HOURS_D1, LEVELS))
        elif days0 or days1:
            reqs[f"wk_pl_2019-{m:02d}"] = ("reanalysis-era5-pressure-levels",
                                           _req(PL_VARS_REQUIRED, m, days0 + days1, HOURS_ALL,
                                                LEVELS_GROUPED))
        if days0 or days1:
            reqs[f"wk_sl_2019-{m:02d}"] = ("reanalysis-era5-single-levels",
                                           _req(SL_VARS, m, days0 + days1, HOURS_ALL))
    return reqs


REQUESTS = build_requests()


def target(name):
    return os.path.join(MET_CACHE, f"era5_{name}.nc")


def load_jobs():
    if os.path.exists(JOBS_FILE):
        with open(JOBS_FILE) as f:
            return json.load(f)
    return {}


def run_chain(c, names, jobs, lock):
    for name in names:
        dataset, req = REQUESTS[name]
        path = target(name)
        while not os.path.exists(path):
            with lock:
                jid = jobs.get(name)
            status = c.get_remote(jid).status if jid else None
            if status == "successful":
                t0 = time.time()
                c.download_results(jid, path + ".part")
                os.replace(path + ".part", path)
                log(f"{name}: downloaded {os.path.getsize(path) / 1e6:.0f} MB in {time.time() - t0:.0f} s")
            elif status in (None, "rejected", "failed", "dismissed"):
                if status is not None:
                    log(f"{name}: job {jid} {status}, resubmitting in {RETRY_S} s")
                    time.sleep(RETRY_S)
                try:
                    remote = c.submit(dataset, req)
                except Exception as e:                       # queue limit: retry later
                    log(f"{name}: submit refused ({str(e)[:120]}), retry in {RETRY_S} s")
                    time.sleep(RETRY_S)
                    continue
                with lock:
                    jobs[name] = remote.request_id
                    with open(JOBS_FILE, "w") as f:
                        json.dump(jobs, f, indent=2)
                log(f"{name}: submitted {remote.request_id}")
                time.sleep(POLL_S)
            else:
                time.sleep(POLL_S)


def main(action):
    os.makedirs(MET_CACHE, exist_ok=True)
    c = make_client()
    if action == "--cost":
        d0, _ = dates_to_download()
        print(f"{len(FLIGHT_DATES)} flights, {len(d0)} need new met, {len(REQUESTS)} requests")
        for name, (dataset, req) in REQUESTS.items():
            print(name, req["day"], c.estimate_costs(dataset, req))
        return
    if action == "--sequential":
        jobs, lock = load_jobs(), threading.Lock()
        pl = [n for n in REQUESTS if n.startswith("wk_pl")]
        sl = [n for n in REQUESTS if n.startswith("wk_sl")]
        threads = [threading.Thread(target=run_chain, args=(c, ch, jobs, lock)) for ch in (pl, sl)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        log("all weekly chains finished")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "--cost")
