"""Diagnostic for tests/cocip_feasibility.py: why is EF = 0 on 15 Jan 2019?
Samples the met along the route at each pressure level (T, RHi, ice
supersaturation) and runs CoCiP BAU (reference humidity scaling) with the
flight moved to each level. Not part of the model."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_feasibility as cf  # noqa: E402
from pycontrails.physics import thermo, units  # noqa: E402
from pycontrails.models.cocip import Cocip  # noqa: E402
from pycontrails.models.humidity_scaling import (  # noqa: E402
    ExponentialBoostLatitudeCorrectionHumidityScaling)


def main(data_dir):
    fl, info = cf.build_flight(data_dir)
    met, rad, _ = cf.load_met(info["t0"], info["t_end"] + pd.Timedelta(hours=20))
    hs = ExponentialBoostLatitudeCorrectionHumidityScaling()
    print(f"set-1 cruise altitude {fl['altitude'][0]:.0f} m "
          f"= {units.m_to_pl(fl['altitude'][0]):.1f} hPa (ISA)")
    print(f"{'hPa':>5} {'alt m':>7} {'T mean K':>8} {'RHi med':>7} {'RHi max':>7} "
          f"{'%wp ISSR':>8} {'%wp ISSR sc':>11} {'SAC km':>7} {'pers km':>7} {'EF J':>10}")
    # strictly inside the 150-250 hPa met domain (250 exactly is rejected by Cocip)
    for p in [245, 225, 200, 175, 163.7, 155]:
        f = fl.copy()
        f["altitude"] = np.full(len(f), units.pl_to_m(p))
        t = f.intersect_met(met["air_temperature"])
        q = f.intersect_met(met["specific_humidity"])
        rhi = thermo.rhi(q, t, np.full(len(f), p * 100.0))
        f["air_temperature"], f["specific_humidity"] = t, q
        q_sc = hs.eval(f)["specific_humidity"]
        rhi_sc = thermo.rhi(q_sc, t, np.full(len(f), p * 100.0))
        r = cf.run_cocip(met, rad, f, hs)
        print(f"{p:5.1f} {units.pl_to_m(p):7.0f} {np.nanmean(t):8.1f} {np.nanmedian(rhi):7.2f} "
              f"{np.nanmax(rhi):7.2f} {100 * np.nanmean(rhi > 1):8.1f} "
              f"{100 * np.nanmean(rhi_sc > 1):11.1f} {r['sac_km']:7.0f} "
              f"{r['persistent_km']:7.0f} {r['ef_total_J']:+10.3e}", flush=True)
    print(f"LONG_01.npz ef for 15 Jan: {info['file_ef_J']:+.3e} J")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
