"""Grouped ERA5 requests for 12 CoCiP flights (15th of each month 2019 + the 16th).

Two requests (pressure levels + single levels) instead of one per day, because
the CDS queue is saturated. Submitted without waiting; download later with
`--download`. Job IDs are stored in met_cache/cds_jobs.json (gitignored).

Usage:
    python tests/cds_batch_requests.py --cost       # check limits, submit nothing
    python tests/cds_batch_requests.py --sequential # submit/wait/download one by one
    python tests/cds_batch_requests.py --submit     # all at once: REJECTED by the CDS
    python tests/cds_batch_requests.py --status
    python tests/cds_batch_requests.py --download

The CDS key is read from ~/.cdsapirc (personal key, not in the repository) and never printed.
"""
import json
import os
import sys
import threading
import time

from ecmwf.datastores import Client

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MET_CACHE = os.path.join(ROOT, "met_cache")
JOBS_FILE = os.path.join(MET_CACHE, "cds_jobs.json")

AREA = [85, -140, 20, 60]                  # N, W, S, E (same as cocip_feasibility.py)
GRID = ["0.25", "0.25"]
MONTHS = [f"{m:02d}" for m in range(1, 13)]
DAYS = ["15", "16"]
HOURS = [f"{h:02d}:00" for h in range(24)]
LEVELS = ["150", "175", "200", "225", "250"]

# Cocip.met_variables + optional (z, cc) and Cocip.rad_variables, CDS long names
PL_VARS = ["temperature", "specific_humidity", "u_component_of_wind",
           "v_component_of_wind", "vertical_velocity",
           "specific_cloud_ice_water_content", "geopotential", "fraction_of_cloud_cover"]
SL_VARS = ["top_net_solar_radiation", "top_net_thermal_radiation"]


def request(variables, levels=None, months=MONTHS):
    req = {"product_type": ["reanalysis"], "variable": variables, "year": ["2019"],
           "month": months, "day": DAYS, "time": HOURS, "area": AREA, "grid": GRID,
           "data_format": "netcdf", "download_format": "unarchived"}
    if levels:
        req["pressure_level"] = levels
    return req


# CDS cost limit (checked with --cost on 2026-12-01): pressure levels 60 000,
# single levels 121 000; cost = 12 x number of fields. All 12 months of
# pressure levels cost 276 480, so they are split into 2-month requests
# (46 080 each). Single levels fit in one request (13 824). 15 Jan pressure
# levels are downloaded twice (also in the test request f82d3be9), ~4 % extra.
PL_MONTH_PAIRS = [MONTHS[i:i + 2] for i in range(0, 12, 2)]

# name -> (dataset, request)
REQUESTS = {
    f"pl_2019_m{p[0]}-{p[1]}_d15-16": ("reanalysis-era5-pressure-levels", request(PL_VARS, LEVELS, p))
    for p in PL_MONTH_PAIRS
}
REQUESTS["sl_2019_m01-12_d15-16"] = ("reanalysis-era5-single-levels", request(SL_VARS))
# Added 2026-12-05: 300 hPa level, so that CoCiP can run at 250 hPa (FL340).
# CoCiP reads the met a few hundred metres below the flight level (wake-vortex
# sinking): with a 250 hPa floor, a flight at 245 hPa loses all its contrails
# (NaN after the wake vortex, EF = 0 without any error). One level, 12 months:
# 4 608 fields, cost 55 296 < 60 000, so one request.
REQUESTS["pl300_2019_m01-12_d15-16"] = ("reanalysis-era5-pressure-levels",
                                        request(PL_VARS, ["300"]))


def make_client():
    cfg = {}
    with open(os.path.expanduser("~/.cdsapirc")) as f:
        for line in f:
            if ":" in line:
                k, v = line.split(":", 1)
                cfg[k.strip()] = v.strip()
    return Client(url=cfg["url"], key=cfg["key"])


def load_jobs():
    if os.path.exists(JOBS_FILE):
        with open(JOBS_FILE) as f:
            return json.load(f)
    return {}


# Test request already queued by cocip_feasibility.py (15 Jan, 01-23 h): waited
# for and downloaded first, never resubmitted (its request is not rebuilt here).
TEST_JOB = ("test_pl_2019-01-15", "f82d3be9-2adf-4cee-a2d1-d3b2ae59721e",
            "era5_pl_2019-01-15_01-23h_85_-140_20_60.nc")
RETRY_S = 1800      # wait after a rejection (queue limit) before resubmitting
POLL_S = 300


def log(msg):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), msg, flush=True)


def run_chain(c, names, jobs, lock):
    """Submit, wait for and download one request at a time (the CDS rejects
    extra queued requests: 'Maximum number queued requests for this dataset')."""
    for name in names:
        if name == TEST_JOB[0]:
            target, request_ = os.path.join(MET_CACHE, TEST_JOB[2]), None
        else:
            target, request_ = os.path.join(MET_CACHE, f"era5_{name}.nc"), REQUESTS[name]
        while not os.path.exists(target):
            with lock:
                jid = jobs.get(name)
            status = c.get_remote(jid).status if jid else None
            if status == "successful":
                t0 = time.time()
                c.download_results(jid, target + ".part")
                os.replace(target + ".part", target)
                log(f"{name}: downloaded {os.path.getsize(target) / 1e6:.0f} MB "
                    f"in {time.time() - t0:.0f} s")
            elif status in (None, "rejected", "failed", "dismissed"):
                if request_ is None:
                    log(f"{name}: job {jid} is {status}, cannot resubmit, skipped")
                    break
                if status is not None:
                    log(f"{name}: job {jid} {status}, resubmitting in {RETRY_S} s")
                    time.sleep(RETRY_S)
                remote = c.submit(*request_)
                with lock:
                    jobs[name] = remote.request_id
                    with open(JOBS_FILE, "w") as f:
                        json.dump(jobs, f, indent=2)
                log(f"{name}: submitted {remote.request_id}")
                time.sleep(60)
            else:
                time.sleep(POLL_S)


def run_sequential():
    """One chain per dataset (pressure levels after the test request; single
    levels), each strictly sequential. Safe to restart: downloaded files and
    job IDs in met_cache/cds_jobs.json are reused."""
    os.makedirs(MET_CACHE, exist_ok=True)
    c = make_client()
    jobs = load_jobs()
    jobs.setdefault(TEST_JOB[0], TEST_JOB[1])
    lock = threading.Lock()
    pl = [TEST_JOB[0]] + [n for n in REQUESTS if n.startswith("pl")]
    sl = [n for n in REQUESTS if n.startswith("sl_")]
    threads = [threading.Thread(target=run_chain, args=(c, ch, jobs, lock)) for ch in (pl, sl)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    log("all chains finished")


def main(action):
    if action == "--sequential":
        return run_sequential()
    os.makedirs(MET_CACHE, exist_ok=True)
    c = make_client()
    jobs = load_jobs()
    for name, (dataset, req) in REQUESTS.items():
        n_items = len(req["variable"]) * len(req.get("pressure_level", [1])) \
            * len(req["month"]) * len(req["day"]) * len(req["time"])
        if action == "--cost":
            cost = c.estimate_costs(dataset, req)
            print(f"{name}: {n_items} fields, CDS cost estimate {cost}")
        elif action == "--submit":
            if name in jobs:
                print(f"{name}: already submitted as {jobs[name]}, skipped")
                continue
            remote = c.submit(dataset, req)
            jobs[name] = remote.request_id
            with open(JOBS_FILE, "w") as f:
                json.dump(jobs, f, indent=2)
            print(f"{name}: submitted, job {remote.request_id}, status {remote.status}")
        elif action == "--status":
            if name in jobs:
                print(f"{name}: {jobs[name]} {c.get_remote(jobs[name]).status}")
        elif action == "--download":
            target = os.path.join(MET_CACHE, f"era5_{name}.nc")
            if os.path.exists(target):
                print(f"{name}: {target} already there")
            elif name in jobs:
                c.download_results(jobs[name], target + ".part")
                os.replace(target + ".part", target)
                print(f"{name}: {os.path.getsize(target) / 1e6:.0f} MB -> {target}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "--cost")
