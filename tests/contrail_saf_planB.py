"""
Plan B for SAF contrails (no ERA5): scale the 365 pre-computed EF of the
LONG files by a literature reduction factor for -50 % nvPM, with a Monte Carlo
on the factor, the contrail efficacy and the flight-to-flight variability.

Literature points (reduction of soot / ice-crystal number -> reduction of
contrail cirrus RF), as given by the user, NOT checked against the papers:
    CoCiP, Rubin-Zuzic et al. (2025): -90 % -> -60 %
    GCM,   Burkhardt et al. (2018):   -80 % -> -50 %
Each point is interpolated to x = -50 % with two forms:
    linear through the origin:  r(x) = r0 * x / x0
    power law, RF ~ N^k:        r(x) = 1 - (1 - x)^k,  k = ln(1 - r0) / ln(1 - x0)
The power law is concave (RF saturates with crystal number), the linear form
is an upper bound on the benefit.

Assumptions (to state in the report):
  - -50 % nvPM EI -> -50 % initial ice crystals (soot-rich regime: EI ~1.4e15 /kg)
  - the same relative reduction applies to the NET EF of every flight (warming
    and cooling flights alike), since the literature values are for net RF
Monte Carlo (choices validated by the user, 2026-12-01):
  - reduction factor ~ U(min, max) of the 4 interpolated values
  - efficacy ~ triangular(0.21, 0.42, 0.63) (+-50 % around Lee et al. 2021,
    a conventional range, no source for the bounds), same draw for BAU and SAF
  - flight variability: bootstrap of the 365 EF/km (resampled with replacement)

Usage: python tests/contrail_saf_planB.py [data_dir]
"""
import csv
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import config as cfg  # noqa: E402
import contrails as con  # noqa: E402
import emissions as em  # noqa: E402

N_SAMPLES = 10_000
SEED = 42
NVPM_REDUCTION = 0.5
LITERATURE = {                       # name: (number reduction x0, RF reduction r0)
    "CoCiP (Rubin-Zuzic et al. 2025)": (0.90, 0.60),
    "GCM (Burkhardt et al. 2018)": (0.80, 0.50),
}
EFFICACY_TRI = (0.21, 0.42, 0.63)    # min, mode, max


def reduction_linear(x, x0, r0):
    return r0 * x / x0


def reduction_power(x, x0, r0):
    k = np.log(1.0 - r0) / np.log(1.0 - x0)
    return 1.0 - (1.0 - x) ** k, k


def co2eq_t(ef_J, efficacy):
    return ef_J * efficacy / (cfg.AGWP100_CO2 * cfg.EARTH_AREA_M2 * cfg.SECONDS_PER_YEAR) / 1e3


def pct(a):
    p5, p50, p95 = np.percentile(a, [5, 50, 95])
    return f"{p50:,.4g}  [5-95 %: {p5:,.4g} to {p95:,.4g}]"


def main(data_dir):
    cdata = con.load_contrails(data_dir)
    distance_km = em.cruise_mission()["distance_m"] / 1e3
    ef_per_km = cdata["ef_J"] / cdata["distance_km"]
    n = len(ef_per_km)

    # deterministic BAU (= set 3)
    bau = con.contrail_impact_precomputed(cdata, distance_km)
    print(f"BAU (set 3): annual EF {bau['annual_ef_J']:.4e} J, "
          f"{bau['annual_co2eq_t']:,.0f} t CO2eq")

    # interpolated reduction factors
    print(f"\nRF reduction for -{NVPM_REDUCTION:.0%} ice crystals:")
    factors = []
    for name, (x0, r0) in LITERATURE.items():
        r_lin = reduction_linear(NVPM_REDUCTION, x0, r0)
        r_pow, k = reduction_power(NVPM_REDUCTION, x0, r0)
        factors += [r_lin, r_pow]
        print(f"  {name}: linear {r_lin:.1%}, power law {r_pow:.1%} (k = {k:.3f})")
    r_min, r_max = min(factors), max(factors)
    r_mid = 0.5 * (r_min + r_max)
    print(f"  -> Monte Carlo range U({r_min:.3f}, {r_max:.3f}), midpoint {r_mid:.1%}")
    print(f"  SAF deterministic (midpoint): {co2eq_t(bau['annual_ef_J'] * (1 - r_mid), cfg.CONTRAIL_EFFICACY):,.0f} t CO2eq")

    # Monte Carlo
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, n, size=(N_SAMPLES, n))
    annual_bau = ef_per_km[idx].mean(axis=1) * distance_km * cfg.FLIGHTS_PER_YEAR
    r = rng.uniform(r_min, r_max, N_SAMPLES)
    eff = rng.triangular(*EFFICACY_TRI, N_SAMPLES)
    annual_saf = annual_bau * (1.0 - r)
    bau_t, saf_t = co2eq_t(annual_bau, eff), co2eq_t(annual_saf, eff)
    avoided_t = bau_t - saf_t

    print(f"\nMonte Carlo, {N_SAMPLES} samples (seed {SEED}), median [5-95 %]:")
    print(f"  BAU annual EF  [J]       {pct(annual_bau)}")
    print(f"  SAF annual EF  [J]       {pct(annual_saf)}")
    print(f"  BAU CO2eq      [t]       {pct(bau_t)}")
    print(f"  SAF CO2eq      [t]       {pct(saf_t)}")
    print(f"  avoided CO2eq  [t]       {pct(avoided_t)}")
    print(f"  P(avoided > 0)           {np.mean(avoided_t > 0):.1%}")
    # contribution of each source: spread with the other two fixed at central values
    print("  spread of avoided CO2eq (5-95 %) with only one source varying:")
    central = bau["annual_ef_J"]
    for label, a in [("bootstrap flights", co2eq_t(annual_bau, cfg.CONTRAIL_EFFICACY) * r_mid),
                     ("reduction factor", co2eq_t(central, cfg.CONTRAIL_EFFICACY) * r),
                     ("efficacy", co2eq_t(central, eff) * r_mid)]:
        p5, p95 = np.percentile(a, [5, 95])
        print(f"    {label:18s} {p5:,.0f} to {p95:,.0f} t")

    out = os.path.join(ROOT, "tests", "contrail_saf_planB_results.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "p5", "median", "p95"])
        for name, a in [("annual_ef_bau_J", annual_bau), ("annual_ef_saf_J", annual_saf),
                        ("co2eq_bau_t", bau_t), ("co2eq_saf_t", saf_t),
                        ("co2eq_avoided_t", avoided_t), ("reduction_factor", r),
                        ("efficacy", eff)]:
            w.writerow([name, *np.percentile(a, [5, 50, 95])])
    print(f"\nWritten: {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data"))
