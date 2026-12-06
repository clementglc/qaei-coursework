"""
Validation of our CoCiP set-up against the pre-computed LONG files: the 12 flights
of tests/cocip_12flights.py (15th of each month 2019), BAU, reference humidity
scaling, flown at 250 hPa (FL340) and 225 hPa with the met extended down to
300 hPa (era5_pl300_*.nc).

Why 300 hPa: CoCiP reads the met a few hundred metres below the flight level
(wake-vortex sinking). With the 150-250 hPa files, a flight at 245 hPa gets NaN
there and loses every contrail without any error (EF = 0 on all 12 flights).
Re-running 225 hPa also shows whether the 250 hPa floor truncated contrails that
sank during their life in the 225 hPa results of cocip_12flights.py.

Output: data_advanced/cocip_validation_250.csv
Usage: python tests/cocip_validation_250.py data
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)
from pycontrails.physics import units  # noqa: E402

LEVELS_HPA = [250.0, 225.0]
OUT = os.path.join(cf.ROOT, "data_advanced", "cocip_validation_250.csv")


def main(data_dir):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    rows = []
    for month in range(1, 13):
        fl0, info = cf.build_flight(data_dir, month=month, day=15)
        met, rad, _ = cf.load_met(info["t0"], info["t_end"] + max_age, with_300=True)
        for p in LEVELS_HPA:
            fl = fl0.copy()
            fl.update(altitude=np.full(len(fl), units.pl_to_m(p)))
            r = cf.run_cocip(met, rad, fl, hs)
            r.update(month=month, pressure_hPa=p, file_ef_J=info["file_ef_J"])
            rows.append(r)
            print(f"{month:2d} {p:5.1f} hPa EF {r['ef_total_J']:+.3e} J, lived {r['lived_km']:5.0f} km "
                  f"| file {info['file_ef_J']:+.3e}", flush=True)
        pd.DataFrame(rows).to_csv(OUT, index=False)
    d = pd.DataFrame(rows)
    for p, g in d.groupby("pressure_hPa"):
        print(f"{p:.0f} hPa: sum EF / sum file = {g.ef_total_J.sum() / g.file_ef_J.sum():.2f}, "
              f"corr = {np.corrcoef(g.ef_total_J, g.file_ef_J)[0, 1]:.2f}, "
              f"flights with EF != 0: {(g.ef_total_J != 0).sum()}/12")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
