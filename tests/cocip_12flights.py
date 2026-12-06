"""
CoCiP on 12 flights (LAX -> JMK, 15th of each month 2019, departure as in the
LONG_MM.npz files), using the grouped ERA5 files of tests/cds_batch_requests.py.

Cases per flight: BAU / SAF (nvPM -50 %) x humidity scaling (reference
ExponentialBoostLatitudeCorrectionHumidityScaling / none) x cruise pressure:
  - 163.7 hPa: set-1 cruise altitude (13 056 m ISA, GEOS-Chem level 32)
  - 225 hPa (11 037 m): lower altitude, where the 15 Jan test flight forms
    persistent contrails; sensitivity case and closer to the common altitude
    of the pre-computed LONG files (exact altitude of those runs unknown)
Output: data_advanced/cocip_12flights_results.csv (one row per flight and case), with
the pre-computed ef of the same day for comparison.

Usage: python tests/cocip_12flights.py data
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
import config as cfg  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)
from pycontrails.physics import units  # noqa: E402

CRUISE_HPA = {"set1_163.7hPa": 163.7, "low_225hPa": 225.0}
DAY = 15
# First version of the advanced method (superseded on 2026-12-06 by
# cocip_altitude_sensitivity.py + cocip_52flights.py, which main.py reads)
OUT = os.path.join(cf.ROOT, "data_advanced", "cocip_12flights_results.csv")


def main(data_dir):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = []
    t_all = time.time()
    for month in range(1, 13):
        bau, info = cf.build_flight(data_dir, month=month, day=DAY)
        saf, _ = cf.build_flight(data_dir, cfg.SCENARIOS["SAF"]["nvPM_factor"], month=month, day=DAY)
        met, rad, _ = cf.load_met(info["t0"], info["t_end"] + max_age)
        for alt_label, p in CRUISE_HPA.items():
            for scen, fl0 in (("BAU", bau), ("SAF", saf)):
                fl = fl0.copy()
                fl["altitude"] = np.full(len(fl), units.pl_to_m(p))
                for hs_label, scaling in (("ref", hs), ("none", None)):
                    r = cf.run_cocip(met, rad, fl, scaling)
                    r.update(month=month, departure=str(info["t0"]), altitude=alt_label,
                             pressure_hPa=p, scenario=scen, humidity_scaling=hs_label,
                             file_ef_J=info["file_ef_J"])
                    rows.append(r)
                    print(f"{info['t0']:%Y-%m-%d} {alt_label:14s} {scen} {hs_label:4s} "
                          f"EF {r['ef_total_J']:+.3e} J, persistent {r['persistent_km']:6.0f} km, "
                          f"edge pts {r['contrail_points_near_domain_edge']}, "
                          f"{r['compute_s']:.0f} s | file ef {info['file_ef_J']:+.3e}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)           # save after each month
    print(f"done in {(time.time() - t_all) / 60:.1f} min -> {OUT}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
