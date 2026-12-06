"""
Altitude sensitivity of CoCiP on the flights whose met is fully downloaded: the
15th and 16th of each month 2019 (24 flights, departure 01:00 UTC), BAU / SAF
(nvPM -50 %) x humidity scaling (reference / none), at
    250 hPa (FL340, about the altitude of the pre-computed LONG files),
    225, 200, 180 hPa and 163.7 hPa (set-1 cruise level of the G650ER).
Met: grouped files of tests/cds_batch_requests.py + the 300 hPa level, so that
every level has met below it for the wake-vortex step.

Limit: on the 16th the met ends at 23:00, 10 h after arrival instead of the 20 h
CoCiP max_age; contrails still alive then are cut (EF = lower bound). Column
met_end_h_after_arrival records it; use the 15th for EF magnitudes.

Output: data_advanced/cocip_altitude_sensitivity_day{15,16}.csv
Usage: python tests/cocip_altitude_sensitivity.py data 15   (or 16)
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

LEVELS_HPA = [250.0, 225.0, 200.0, 180.0, 163.7]


def main(data_dir, day):
    out = os.path.join(cf.ROOT, "data_advanced", f"cocip_altitude_sensitivity_day{day}.csv")
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = []
    for month in range(1, 13):
        bau, info = cf.build_flight(data_dir, month=month, day=day)
        saf, _ = cf.build_flight(data_dir, cfg.SCENARIOS["SAF"]["nvPM_factor"], month=month, day=day)
        met_end = min(info["t_end"] + max_age, pd.Timestamp(2019, month, 16, 23))
        met, rad, _ = cf.load_met(info["t0"], met_end, with_300=True)
        for p in LEVELS_HPA:
            for scen, fl0 in (("BAU", bau), ("SAF", saf)):
                fl = fl0.copy()
                fl.update(altitude=np.full(len(fl), units.pl_to_m(p)))
                for hs_label, scaling in (("ref", hs), ("none", None)):
                    r = cf.run_cocip(met, rad, fl, scaling)
                    r.update(date=f"{info['t0']:%Y-%m-%d}", month=month, day=day,
                             pressure_hPa=p, altitude_m=units.pl_to_m(p), scenario=scen,
                             humidity_scaling=hs_label,
                             met_end_h_after_arrival=(met_end - info["t_end"]) / pd.Timedelta(hours=1),
                             file_ef_J=info["file_ef_J"])
                    rows.append(r)
                    print(f"{r['date']} {p:5.1f} {scen} {hs_label:4s} EF {r['ef_total_J']:+.3e} J, "
                          f"lived {r['lived_km']:5.0f} km, max age {r['max_age_h']:4.1f} h "
                          f"| file {info['file_ef_J']:+.3e}", flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)
    print(f"-> {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data", int(sys.argv[2]) if len(sys.argv) > 2 else 15)
