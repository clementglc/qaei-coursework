"""Check: does dropping the optional met variables (geopotential z, cloud cover cc)
change CoCiP? The weekly flights (cocip_52flights.py) use only the 6 required
variables; the 15th flights use all 8. Same flights (15th of each month, BAU,
reference humidity scaling) at 225 hPa, where contrails form, with and without
z and cc.

Usage: python tests/cocip_check_optional_vars.py data [months...]
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
from pycontrails.datalib.ecmwf import ERA5  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)
from pycontrails.physics import units  # noqa: E402


def main(data_dir, months):
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    max_age = pd.Timedelta(Cocip.default_params.max_age)
    for month in months:
        fl, info = cf.build_flight(data_dir, month=month, day=15)
        fl.update(altitude=np.full(len(fl), units.pl_to_m(225.0)))
        met, rad, meta = cf.load_met(info["t0"], info["t_end"] + max_age)
        ds = meta["ds_pl"][["t", "q", "u", "v", "w", "ciwc"]]
        tl = (met.data.time.values[0], met.data.time.values[-1])
        met6 = ERA5(time=[pd.Timestamp(t).to_pydatetime() for t in tl], variables=Cocip.met_variables,
                    pressure_levels=cf.PRESSURE_LEVELS, cachestore=None).open_metdataset(dataset=ds)
        a = cf.run_cocip(met, rad, fl, hs)
        b = cf.run_cocip(met6, rad, fl, hs)
        print(f"{month:2d} EF all vars {a['ef_total_J']:+.3e} | required only {b['ef_total_J']:+.3e} "
              f"| ratio {b['ef_total_J'] / a['ef_total_J'] if a['ef_total_J'] else float('nan'):.3f} "
              f"| lived km {a['lived_km']:.0f} / {b['lived_km']:.0f}", flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    main(args[0] if args else "data", [int(m) for m in args[1:]] or [1, 6, 10])
