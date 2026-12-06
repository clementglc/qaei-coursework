"""Re-runs tests/cocip_52flights.py every 15 min while the ERA5 downloads of
tests/cds_weekly_requests.py arrive (already computed flights and flights
without met are skipped), until the 52 flights are done.

Usage: python tests/run_weekly_when_ready.py data
"""
import os
import subprocess
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cocip_52flights as w  # noqa: E402

WAIT_S = 900


def n_done():
    return pd.read_csv(w.OUT)["date"].nunique() if os.path.exists(w.OUT) else 0


def main(data_dir):
    while n_done() < len(w.FLIGHT_DATES):
        subprocess.run([sys.executable, "-u", "-W", "ignore", w.__file__, data_dir], check=False)
        print(time.strftime("%Y-%m-%d %H:%M"), f"{n_done()}/{len(w.FLIGHT_DATES)} flights done",
              flush=True)
        if n_done() < len(w.FLIGHT_DATES):
            time.sleep(WAIT_S)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data")
