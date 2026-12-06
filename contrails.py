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
import pandas as pd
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


# ---------------------------------------------------------------------------
# Advanced method: our CoCiP runs (see config.py, set 3 advanced)
# ---------------------------------------------------------------------------
def load_cocip_results(directory=cfg.COCIP_DIR, files=cfg.COCIP_FILES):
    """
    CSV files of the tests/ scripts, one row per flight and case (pressure_hPa,
    scenario, humidity_scaling), EF in ef_total_J, contrail life in lived_km
    (contrail_age > 0) and max_age_h. Adds `source` (day15 / day16 / weekly);
    weekly flights on the 15th are dropped (already in day15). Missing files
    are skipped (the weekly sample grows as the ERA5 downloads arrive).
    """
    parts = []
    for source, name in files.items():
        path = os.path.join(directory, name)
        if not os.path.exists(path):
            continue
        d = pd.read_csv(path)
        d["source"] = source
        d["day"] = pd.to_datetime(d["date"]).dt.day
        if source == "weekly":
            d = d[d["day"] != 15]
        parts.append(d)
    if not parts:
        raise FileNotFoundError(f"no CoCiP result file in {directory}")
    df = pd.concat(parts, ignore_index=True)
    df["pressure_hPa"] = df["pressure_hPa"].round(1)
    return df


def cocip_sample(cocip_df, pressure_hPa):
    """
    Flights used at one pressure level. Reference level: every source, minus the
    16th flights whose contrails reached the end of the met (none so far: the
    check is kept for later runs). Other levels: the 15th only (full met), so that
    every level uses the same 12 days.
    """
    d = cocip_df[cocip_df["pressure_hPa"] == round(pressure_hPa, 1)]
    if round(pressure_hPa, 1) != round(cfg.COCIP_REFERENCE_HPA, 1):
        return d[d["source"] == "day15"]
    cut = (d["source"] == "day16") & (d["max_age_h"] >= d["met_end_h_after_arrival"] - 0.5)
    return d[~d["date"].isin(d.loc[cut, "date"])]


def _cocip_ef(cocip_df, scenario, pressure_hPa, humidity):
    d = cocip_sample(cocip_df, pressure_hPa)
    sel = d[(d["scenario"] == scenario) & (d["humidity_scaling"] == humidity)].sort_values("date")
    if sel.empty or sel["date"].duplicated().any():
        raise ValueError(f"CoCiP sample {scenario}/{pressure_hPa}/{humidity}: {len(sel)} rows, "
                         f"{sel['date'].duplicated().sum()} duplicated dates")
    return sel["ef_total_J"].to_numpy(), sel


def frequency_upper_bound(k, n, conf=0.95):
    """One-sided upper bound of a frequency after k events in n trials (exact
    binomial, Clopper-Pearson); k = 0 gives 1 - 0.05**(1/n) ~ 3/n."""
    from scipy.stats import beta
    return 1.0 if k >= n else float(beta.ppf(conf, k + 1, n - k))


def contrail_impact_cocip(cocip_df, distance_km, scenario="BAU",
                          pressure_hPa=cfg.COCIP_REFERENCE_HPA,
                          humidity=cfg.COCIP_REFERENCE_HUMIDITY,
                          flights_per_year=cfg.FLIGHTS_PER_YEAR):
    """
    Advanced method: mean EF per km of our CoCiP flights (on the route of the
    LONG files, distance_in_km), applied to our route distance and to every
    flight of the year -- same scaling as the basic method, but with the
    G650ER/BR725 at a given cruise level and SAF nvPM.
    """
    ef, sel = _cocip_ef(cocip_df, scenario, pressure_hPa, humidity)
    ef_per_km = ef / cfg.CONTRAIL_FILE_DISTANCE_KM
    annual_ef = ef_per_km.mean() * distance_km * flights_per_year
    n_persist = int((sel["lived_km"] > 0).sum())
    return {
        "method": "cocip_sample", "scenario": scenario, "pressure_hPa": pressure_hPa,
        "altitude": f"{pressure_hPa:g} hPa", "humidity_scaling": humidity,
        "n_flights_simulated": len(ef),
        "sources": ", ".join(f"{k} {v}" for k, v in sel["source"].value_counts().items()),
        "mean_ef_per_flight_J": ef.mean(),
        "median_ef_per_flight_J": np.median(ef),
        "mean_ef_per_km_J": ef_per_km.mean(),
        "annual_ef_J": annual_ef,
        "annual_co2eq_t": ef_to_co2eq_kg(annual_ef) / 1e3,
        "pct_warming": 100.0 * np.mean(ef > 0),
        "pct_cooling": 100.0 * np.mean(ef < 0),
        "pct_zero": 100.0 * np.mean(ef == 0),
        "n_flights_persistent": n_persist,
        "pct_persistent_upper95": 100.0 * frequency_upper_bound(n_persist, len(ef)),
        "lived_km_mean": sel["lived_km"].mean(),
        "file_mean_ef_same_days_J": sel["file_ef_J"].mean(),
    }


def contrail_monte_carlo(cocip_df, distance_km, pressure_hPa, n=cfg.MC_SAMPLES, seed=cfg.MC_SEED,
                         flights_per_year=cfg.FLIGHTS_PER_YEAR):
    """
    Monte Carlo on the annual contrail CO2eq [t] for BAU, SAF and avoided:
      - meteorology: bootstrap of the sampled flights (BAU and SAF of the same
        day drawn together);
      - humidity scaling: ref or none, probability 1/2 each;
      - efficacy: triangular(config.CONTRAIL_EFFICACY_TRIANGULAR).
    Returns the samples and their 5th / 50th / 95th percentiles.
    """
    rng = np.random.default_rng(seed)
    ef, dates = {}, None
    for s in ("BAU", "SAF"):
        for h in ("ref", "none"):
            e, sel = _cocip_ef(cocip_df, s, pressure_hPa, h)
            if dates is not None and not np.array_equal(dates, sel["date"].to_numpy()):
                raise ValueError(f"CoCiP sample at {pressure_hPa} hPa: cases on different dates")
            dates, ef[(s, h)] = sel["date"].to_numpy(), e
    m = len(dates)
    idx = rng.integers(0, m, size=(n, m))
    use_ref = rng.random(n) < 0.5
    eff = rng.triangular(*cfg.CONTRAIL_EFFICACY_TRIANGULAR, n)
    scale = distance_km / cfg.CONTRAIL_FILE_DISTANCE_KM * flights_per_year
    k = eff / (cfg.AGWP100_CO2 * cfg.EARTH_AREA_M2 * cfg.SECONDS_PER_YEAR) / 1e3   # t per J
    out = {}
    for s in ("BAU", "SAF"):
        mean_ef = np.where(use_ref, ef[(s, "ref")][idx].mean(axis=1),
                           ef[(s, "none")][idx].mean(axis=1))
        out[f"{s}_t"] = mean_ef * scale * k
    out["avoided_t"] = out["BAU_t"] - out["SAF_t"]
    pct = {key: np.percentile(v, [5, 50, 95]) for key, v in out.items()}
    return {"altitude": f"{pressure_hPa:g} hPa", "pressure_hPa": pressure_hPa, "n": n,
            "n_flights": m, "samples": out, "percentiles": pct, "efficacy": eff, "use_ref": use_ref}


def altitude_table(cocip_df, distance_km, levels=cfg.COCIP_ALTITUDE_LEVELS_HPA):
    """
    One row per cruise level, on the same flights (15th of each month): share of
    flights with persistent contrails, annual contrail CO2eq for BAU and SAF
    (both humidity scalings), SAF effect, and agreement with the LONG files.
    """
    rows = []
    for p in levels:
        d = cocip_df[(cocip_df["pressure_hPa"] == round(p, 1)) & (cocip_df["source"] == "day15")]
        if d.empty:
            continue
        r = {"pressure_hPa": p, "altitude_m": float(d["altitude_m"].iloc[0])
             if "altitude_m" in d else np.nan}
        r["flight_level"] = r["altitude_m"] / 0.3048 / 100
        for s in ("BAU", "SAF"):
            for h in ("ref", "none"):
                sel = d[(d["scenario"] == s) & (d["humidity_scaling"] == h)].sort_values("date")
                annual = (sel["ef_total_J"] / cfg.CONTRAIL_FILE_DISTANCE_KM).mean() \
                    * distance_km * cfg.FLIGHTS_PER_YEAR
                r[f"{s}_{h}_tCO2eq"] = ef_to_co2eq_kg(annual) / 1e3
                if s == "BAU" and h == "ref":
                    r["n_flights"] = len(sel)
                    r["n_persistent"] = int((sel["lived_km"] > 0).sum())
                    r["ratio_to_files"] = sel["ef_total_J"].sum() / sel["file_ef_J"].sum()
                    r["corr_with_files"] = (np.corrcoef(sel["ef_total_J"], sel["file_ef_J"])[0, 1]
                                            if sel["ef_total_J"].std() > 0 else np.nan)
        for h in ("ref", "none"):
            b = r[f"BAU_{h}_tCO2eq"]
            r[f"SAF_change_{h}_pct"] = 100.0 * (r[f"SAF_{h}_tCO2eq"] / b - 1) if b else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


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


SAF_COLOR = "#2a9d8f"


def _day15_ef(cocip_df, scenario, pressure_hPa, humidity):
    d = cocip_df[(cocip_df["source"] == "day15") & (cocip_df["pressure_hPa"] == round(pressure_hPa, 1))
                 & (cocip_df["scenario"] == scenario) & (cocip_df["humidity_scaling"] == humidity)]
    return d.sort_values("date")


def plot_cocip_comparison(cocip_df, path, humidity=cfg.COCIP_REFERENCE_HUMIDITY):
    """EF of the same 12 flights (15th of each month): pre-computed LONG files
    vs our CoCiP runs at 250 hPa (validation), 225 hPa (BAU, SAF) and at the
    set-1 level 163.7 hPa."""
    v = _day15_ef(cocip_df, "BAU", 250.0, humidity)
    lo_b = _day15_ef(cocip_df, "BAU", cfg.COCIP_SENSITIVITY_HPA, humidity)
    lo_s = _day15_ef(cocip_df, "SAF", cfg.COCIP_SENSITIVITY_HPA, humidity)
    ref = _day15_ef(cocip_df, "BAU", cfg.COCIP_REFERENCE_HPA, humidity)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    _style(ax)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.plot(ref["month"], ref["file_ef_J"] / 1e15, "o", mfc="white", mec=INK, mew=1.5, ms=8,
            label="Pre-computed LONG files (basic method)")
    if len(v) > 2:
        r = np.corrcoef(v["ef_total_J"], v["file_ef_J"])[0, 1]
        ax.plot(v["month"] - 0.2, v["ef_total_J"] / 1e15, "^", color=INK, ms=7,
                label=f"Our CoCiP, 250 hPa, BAU (validation, r = {r:.2f})")
    ax.plot(lo_b["month"] - 0.07, lo_b["ef_total_J"] / 1e15, "o", color=WARM, ms=8,
            label=f"Our CoCiP, {cfg.COCIP_SENSITIVITY_HPA:g} hPa, BAU")
    ax.plot(lo_s["month"] + 0.07, lo_s["ef_total_J"] / 1e15, "D", color=SAF_COLOR, ms=7,
            label=f"Our CoCiP, {cfg.COCIP_SENSITIVITY_HPA:g} hPa, SAF nvPM −50 %")
    ax.plot(ref["month"] + 0.2, ref["ef_total_J"] / 1e15, "s", color=MUTED, ms=7,
            label=f"Our CoCiP, {cfg.COCIP_REFERENCE_HPA:g} hPa (set-1 cruise), BAU and SAF")
    ax.set_xticks(np.arange(1, 13), MONTH_NAMES)
    ax.set_ylabel("Contrail energy forcing per flight [10$^{15}$ J]", color=INK)
    ax.set_title("Contrail energy forcing, LAX → JMK on the 15th of each month 2019 "
                 f"(ERA5, humidity scaling: {humidity})", fontsize=10.5, color=INK)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=9)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_monte_carlo(mc, path):
    """Distribution of the annual contrail CO2eq avoided by SAF (Monte Carlo)."""
    a = mc["samples"]["avoided_t"] / 1e3
    p5, p50, p95 = mc["percentiles"]["avoided_t"] / 1e3
    fig, ax = plt.subplots(figsize=(8, 4.4))
    _style(ax)
    ax.hist(a, bins=50, color=SAF_COLOR, edgecolor="white", linewidth=0.5)
    for v, ls, lab in ((p50, "--", f"Median {p50:,.1f} kt"),
                       (p5, ":", f"5–95 %: {p5:,.1f} to {p95:,.1f} kt"), (p95, ":", None)):
        ax.axvline(v, color=INK, linestyle=ls, linewidth=1.2, label=lab)
    ax.set_xlabel("Contrail CO$_2$eq avoided by SAF [kt yr$^{-1}$]", color=INK)
    ax.set_ylabel(f"Samples (of {mc['n']:,})", color=INK)
    ax.set_title(f"Monte Carlo, CoCiP at {mc['altitude']}: weather (bootstrap of "
                 f"{mc['n_flights']} flights), humidity scaling, efficacy", fontsize=10, color=INK)
    ax.legend(frameon=False)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_altitude(table, basic_t, path, reference_hPa=cfg.COCIP_REFERENCE_HPA):
    """Annual contrail CO2eq (BAU, SAF; reference humidity scaling) against the
    cruise level, on the same 12 flights, with the basic-method value."""
    t = table.sort_values("altitude_m")
    y = t["flight_level"].to_numpy()
    fig, ax = plt.subplots(figsize=(8, 4.8))
    _style(ax)
    ax.axvline(basic_t / 1e3, color=INK, linestyle="--", linewidth=1.2,
               label=f"Basic method (LONG files): {basic_t / 1e3:,.0f} kt")
    ax.plot(t["BAU_ref_tCO2eq"] / 1e3, y, "-o", color=WARM, linewidth=2, ms=8, label="CoCiP, BAU")
    ax.plot(t["SAF_ref_tCO2eq"] / 1e3, y, "-D", color=SAF_COLOR, linewidth=2, ms=7,
            label="CoCiP, SAF nvPM −50 %")
    xmax = max(basic_t / 1e3, t["BAU_ref_tCO2eq"].max() / 1e3) * 1.08
    for _, r in t.iterrows():
        x_lab = max(r["BAU_ref_tCO2eq"], r["SAF_ref_tCO2eq"], 0) / 1e3
        ax.annotate(f"persistent contrails on {r['n_persistent']:.0f}/{r['n_flights']:.0f} flights",
                    (x_lab, r["flight_level"]), ha="left", va="center", fontsize=8.5, color=MUTED,
                    xytext=(10, 0), textcoords="offset points",
                    bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    ref = t[t["pressure_hPa"].round(1) == round(reference_hPa, 1)]
    if len(ref):
        ax.axhline(ref["flight_level"].iloc[0], color=MUTED, linewidth=0.8, linestyle=":")
    ax.set_yticks(y, [f"FL{fl:.0f}\n{p:g} hPa" for fl, p in zip(y, t["pressure_hPa"])])
    ax.set_xlim(-0.02 * xmax, xmax)
    ax.set_xlabel("Annual contrail climate impact [kt CO$_2$eq yr$^{-1}$]", color=INK)
    ax.set_ylabel("Cruise level (ISA)", color=INK)
    ax.set_title("Contrails vs cruise altitude, LAX → JMK, 15th of each month 2019 "
                 "(dotted: G650ER set-1 cruise)", fontsize=10, color=INK)
    ax.legend(frameon=False, loc="center", bbox_to_anchor=(0.6, 0.72), fontsize=9)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Method registry (basic / advanced)
# ---------------------------------------------------------------------------
CONTRAIL_METHODS = {
    "precomputed": contrail_impact_precomputed,     # basic: contrail_data = load_contrails()
    "cocip_sample": contrail_impact_cocip,          # advanced: contrail_data = load_cocip_results()
}
