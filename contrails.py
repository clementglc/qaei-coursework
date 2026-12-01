"""
Set 3 -- Contrails (QAEI coursework), basic method.

Pre-computed pyContrails (CoCiP) simulations, 2019 meteorology, one LAX -> JMK
flight per day: data/QAEI_Contrails/LONG_MM.npz with
    distance_in_km (scalar), waypoints [N x 2] (lon, lat),
    ef [D] (energy forcing per flight, J), time [D] (departure, UTC).
Annual forcing and CO2-equivalent following QAEI Tutorial 3/4 (Teoh et al. 2020).
The method is selected by name through CONTRAIL_METHODS (end of file).
"""

import os

import numpy as np
import matplotlib.pyplot as plt

import config as cfg

MONTH_NAMES = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
               "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load_contrails(data_dir, airline="LONG"):
    """Read the 12 monthly files. Returns a dict of concatenated arrays
    (ef [J], time, month) plus distance_in_km and waypoints."""
    ef, time, month, dist, wps = [], [], [], [], None
    for m in range(1, 13):
        d = np.load(os.path.join(data_dir, "QAEI_Contrails", f"{airline}_{m:02d}.npz"))
        ef.append(d["ef"].astype(float))
        time.append(d["time"])
        month.append(np.full(len(d["ef"]), m))
        dist.append(float(d["distance_in_km"]))
        if wps is None:
            wps = d["waypoints"]
    if max(dist) - min(dist) > 1e-6:
        print(f"  WARNING: distance_in_km differs between months: {sorted(set(dist))}")
    return {
        "ef_J": np.concatenate(ef),
        "time": np.concatenate(time),
        "month": np.concatenate(month),
        "distance_km": dist[0],
        "waypoints": wps,
    }


def departure_times(time):
    """Departure times found in the files (UTC) and the corresponding local
    time at LAX (PST/PDT, 2019 rule in config). See config.py: the files say
    01:00 UTC, the specification 09:00 UTC; nothing is corrected."""
    t = time.astype("datetime64[m]")
    utc_hhmm = sorted(set(str(x)[11:16] for x in t))
    dst_start, dst_end = (np.datetime64(s) for s in cfg.LAX_DST_2019_UTC)
    in_dst = (t >= dst_start) & (t < dst_end)
    offset_h = np.where(in_dst, cfg.LAX_UTC_OFFSET_DST_H, cfg.LAX_UTC_OFFSET_STANDARD_H)
    local = t + offset_h.astype("timedelta64[h]")
    local_hhmm = sorted(set(str(x)[11:16] for x in local))
    return {"utc": utc_hhmm, "lax_local": local_hhmm,
            "n_dst": int(in_dst.sum()), "n_standard": int((~in_dst).sum()),
            "local_date_shift_days": int(np.unique(local.astype("datetime64[D]")
                                                   - t.astype("datetime64[D]"))[0]
                                         .astype(int))}


# ---------------------------------------------------------------------------
# Impact
# ---------------------------------------------------------------------------
def ef_to_co2eq_kg(ef_J):
    """CO2eq [kg] = EF x efficacy / (AGWP100_CO2 x A_Earth x s per year)."""
    return ef_J * cfg.CONTRAIL_EFFICACY / (cfg.AGWP100_CO2 * cfg.EARTH_AREA_M2
                                           * cfg.SECONDS_PER_YEAR)


def contrail_impact_precomputed(contrail_data, distance_km, flights_per_year=cfg.FLIGHTS_PER_YEAR):
    """
    Basic method: mean EF per km of the 365 simulated flights, applied to our
    route distance and to every flight of the year (outbound = return).
    """
    ef = contrail_data["ef_J"]
    ef_per_km = ef / contrail_data["distance_km"]                 # J/km, per flight
    annual_ef = ef_per_km.mean() * distance_km * flights_per_year
    n = len(ef)
    return {
        "n_flights_simulated": n,
        "mean_ef_per_flight_J": ef.mean(),
        "median_ef_per_flight_J": np.median(ef),
        "mean_ef_per_km_J": ef_per_km.mean(),
        "annual_ef_J": annual_ef,
        # check: sum of the 365 daily flights x 2 legs (same, up to the
        # distance ratio between our route and the simulated one)
        "annual_ef_check_J": ef.sum() * flights_per_year / n,
        "annual_co2eq_t": ef_to_co2eq_kg(annual_ef) / 1e3,
        "pct_warming": 100.0 * np.mean(ef > 0),
        "pct_cooling": 100.0 * np.mean(ef < 0),
        "pct_zero": 100.0 * np.mean(ef == 0),
    }


def contrail_impact(contrail_data, distance_km, method="precomputed", **kwargs):
    """Annual contrail forcing and CO2eq with the selected method."""
    return CONTRAIL_METHODS[method](contrail_data, distance_km, **kwargs)


def monthly_stats(contrail_data):
    """Per-month n, mean, std, median, min, max of EF per km [J/km]."""
    ef_km = contrail_data["ef_J"] / contrail_data["distance_km"]
    rows = []
    for m in range(1, 13):
        x = ef_km[contrail_data["month"] == m]
        rows.append({"month": m, "n": len(x), "mean": x.mean(), "std": x.std(ddof=1),
                     "median": np.median(x), "min": x.min(), "max": x.max()})
    return rows


# ---------------------------------------------------------------------------
# Figures (for the report)
# ---------------------------------------------------------------------------
INK, MUTED, GRID = "#1a1a1a", "#666666", "#d9d9d9"
WARM, COOL, POINT = "#c4423a", "#2f6db5", "#8fb3d9"


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def plot_monthly(contrail_data, stats, path):
    """All flights (points) + monthly mean +- 1 standard deviation, EF per km."""
    ef_km = contrail_data["ef_J"] / contrail_data["distance_km"] / 1e9     # GJ/km
    month = contrail_data["month"]
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    _style(ax)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.scatter(month + rng.uniform(-0.25, 0.25, len(month)), ef_km, s=9,
               color=POINT, alpha=0.8, linewidths=0, label="Individual flights (1 per day)")
    means = np.array([r["mean"] for r in stats]) / 1e9
    stds = np.array([r["std"] for r in stats]) / 1e9
    ax.errorbar(np.arange(1, 13), means, yerr=stds, fmt="o", color=INK, markersize=6,
                capsize=4, linewidth=1.5, label="Monthly mean ± 1 std")
    ax.set_xticks(range(1, 13), MONTH_NAMES)
    ax.set_ylabel("Contrail energy forcing per km [GJ km$^{-1}$]", color=INK)
    ax.set_title("Contrail energy forcing per flight, LAX → JMK, 2019 meteorology "
                 "(pyContrails, basic data)", fontsize=10.5, color=INK)
    ax.legend(frameon=False, loc="upper center", ncol=2)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_hist(contrail_data, impact, path):
    """Distribution of EF per flight, warming (ef > 0) vs cooling (ef < 0)."""
    ef = contrail_data["ef_J"] / 1e15                     # plotted in 1e15 J
    # ~40 bins with 0 as a bin edge, so each bar is either warming or cooling
    width = (ef.max() - ef.min()) / 40
    bins = np.arange(np.floor(ef.min() / width), np.ceil(ef.max() / width) + 1) * width
    fig, ax = plt.subplots(figsize=(8, 4.6))
    _style(ax)
    ax.hist(ef[ef < 0], bins=bins, color=COOL, edgecolor="white", linewidth=0.6,
            label=f"Net cooling (ef < 0): {impact['pct_cooling']:.1f} %")
    ax.hist(ef[ef > 0], bins=bins, color=WARM, edgecolor="white", linewidth=0.6,
            label=f"Net warming (ef > 0): {impact['pct_warming']:.1f} %")
    ax.axvline(0, color=MUTED, linewidth=0.8)
    ax.axvline(impact["mean_ef_per_flight_J"] / 1e15, color=INK, linestyle="--", linewidth=1.2,
               label=f"Mean {impact['mean_ef_per_flight_J']:.2e} J")
    ax.axvline(impact["median_ef_per_flight_J"] / 1e15, color=INK, linestyle=":", linewidth=1.2,
               label=f"Median {impact['median_ef_per_flight_J']:.2e} J")
    ax.set_xlabel("Contrail energy forcing per flight [10$^{15}$ J]", color=INK)
    ax.set_ylabel("Number of flights (of 365)", color=INK)
    ax.set_title(f"Distribution of contrail energy forcing per flight, LAX → JMK, 2019 "
                 f"({impact['pct_zero']:.1f} % of flights: ef = 0)", fontsize=10.5, color=INK)
    ax.legend(frameon=False)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Method registry (basic / advanced)
# ---------------------------------------------------------------------------
CONTRAIL_METHODS = {
    "precomputed": contrail_impact_precomputed,
    # "cocip": ...   (advanced, set 3)
}
