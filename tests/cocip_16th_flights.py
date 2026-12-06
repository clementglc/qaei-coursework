"""
CoCiP on 12 extra flights (16th of each month 2019, departure 01:00 UTC as in the
LONG_MM.npz files) at the set-1 cruise level (163.7 hPa), BAU / SAF x humidity
scaling (reference / none). No download: the grouped ERA5 files of
tests/cds_batch_requests.py (15-16 of each month) already cover these days.

Limit: the met ends on the 16th at 23:00, i.e. 10 h after arrival instead of the
20 h CoCiP max_age, so a contrail living more than ~10 h would be cut (EF is then
a lower bound). Column met_end_h_after_arrival records it.

Output: data_advanced/cocip_16th_results.csv
Usage: python tests/cocip_16th_flights.py data
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
import config as cfg  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)
from pycontrails.physics import units  # noqa: E402

CRUISE_HPA = 163.7
DAY = 16
OUT = os.path.join(cf.ROOT, "data_advanced", "cocip_16th_results.csv")


def main(data_dir):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = []
    for month in range(1, 13):
        bau, info = cf.build_flight(data_dir, month=month, day=DAY)
        saf, _ = cf.build_flight(data_dir, cfg.SCENARIOS["SAF"]["nvPM_factor"], month=month, day=DAY)
        met_end = min(info["t_end"] + max_age, pd.Timestamp(2019, month, DAY, 23))
        met, rad, _ = cf.load_met(info["t0"], met_end)
        for scen, fl0 in (("BAU", bau), ("SAF", saf)):
            fl = fl0.copy()
            fl.update(altitude=np.full(len(fl), units.pl_to_m(CRUISE_HPA)))
            for hs_label, scaling in (("ref", hs), ("none", None)):
                r = cf.run_cocip(met, rad, fl, scaling)
                r.update(date=f"{info['t0']:%Y-%m-%d}", month=month, departure=str(info["t0"]),
                         pressure_hPa=CRUISE_HPA, scenario=scen, humidity_scaling=hs_label,
                         met_end_h_after_arrival=(met_end - info["t_end"]) / pd.Timedelta(hours=1),
                         file_ef_J=info["file_ef_J"])
                rows.append(r)
                print(f"{info['t0']:%Y-%m-%d} {scen} {hs_label:4s} EF {r['ef_total_J']:+.3e} J, "
                      f"SAC {r['sac_km']:5.0f} km, persistent {r['persistent_km']:5.0f} km, "
                      f"lived {r['lived_km']:5.0f} km, max age {r['max_age_h']:.1f} h "
                      f"| file ef {info['file_ef_J']:+.3e}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
