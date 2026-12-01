"""
Set 1 -- Emissions (QAEI coursework).

Function names follow QAEI Tutorial 1: calc_LTO, cruise_mission, cruise_fuel,
NOx_EI, nvPM_EI, calc_waypoints, grid_fuel.

Swappable steps (basic vs advanced method) are selected by name through the
registries CRUISE_FUEL_METHODS and NVPM_METHODS at the end of this file.
All assumptions come from config.py.
"""

import numpy as np

import config as cfg


# ---------------------------------------------------------------------------
# Geometry and atmosphere helpers
# ---------------------------------------------------------------------------
def dms_to_deg(dms):
    """(deg, min, sec, hemisphere) -> signed decimal degrees."""
    d, m, s, hemi = dms
    value = d + m / 60.0 + s / 3600.0
    return -value if hemi in ("S", "W") else value


def airport_latlon(airport):
    """Airport dict from config -> (lat, lon) in decimal degrees."""
    return dms_to_deg(airport["lat"]), dms_to_deg(airport["lon"])


def great_circle_distance(lat1, lon1, lat2, lon2, radius=cfg.EARTH_RADIUS_M):
    """Great-circle distance [m] (haversine formula), inputs in degrees."""
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dlat = p2 - p1
    dlon = np.radians(lon2 - lon1)
    h = np.sin(dlat / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlon / 2) ** 2
    return 2.0 * radius * np.arcsin(np.sqrt(h))


def isa(z):
    """ISA temperature [K] and pressure [Pa] at pressure altitude z [m] (0-20 km)."""
    if z <= cfg.ISA_Z_TROPOPAUSE:
        T = cfg.ISA_T0 - cfg.ISA_LAPSE * z
        p = cfg.ISA_P0 * (T / cfg.ISA_T0) ** (cfg.G0 / (cfg.R_AIR * cfg.ISA_LAPSE))
    else:
        T, p11 = isa(cfg.ISA_Z_TROPOPAUSE)
        p = p11 * np.exp(-cfg.G0 * (z - cfg.ISA_Z_TROPOPAUSE) / (cfg.R_AIR * T))
    return T, p


def isa_pressure_altitude(p):
    """Inverse of isa(): pressure [Pa] -> pressure altitude [m] (0-20 km)."""
    T11, p11 = isa(cfg.ISA_Z_TROPOPAUSE)
    if p >= p11:
        return (cfg.ISA_T0 / cfg.ISA_LAPSE) * (
            1.0 - (p / cfg.ISA_P0) ** (cfg.R_AIR * cfg.ISA_LAPSE / cfg.G0))
    return cfg.ISA_Z_TROPOPAUSE + cfg.R_AIR * T11 / cfg.G0 * np.log(p11 / p)


def gc_level_pressure(level=cfg.GC_CRUISE_LEVEL, p_surf_hpa=cfg.GC_SURFACE_PRESSURE_HPA):
    """Midpoint pressure [Pa] of a GEOS-Chem L72 level (mean of its two edges)."""
    edges = [cfg.GC_AP_HPA[e] + cfg.GC_BP[e] * p_surf_hpa for e in (level, level + 1)]
    return 100.0 * 0.5 * (edges[0] + edges[1])


# ---------------------------------------------------------------------------
# LTO cycle
# ---------------------------------------------------------------------------
def calc_LTO(eedb=cfg.EEDB, times_min=cfg.LTO_TIMES_MIN, n_engines=cfg.N_ENGINES):
    """
    Fuel and emissions of one ICAO LTO cycle (below 3 000 ft), all engines.
    LTO = sum over modes of FF x time x EI (T1). EEDB fuel flows are used as
    certified (no installation correction).
    Returns a dict of per-mode arrays and totals [kg, or number for nvPM].
    """
    fuel = eedb["fuel_flow_kg_s"] * times_min * 60.0 * n_engines        # kg
    out = {
        "fuel_kg": fuel,
        "CO2_kg": fuel * cfg.EI_CO2,
        "H2O_kg": fuel * cfg.EI_H2O,
        "NOx_kg": fuel * eedb["EI_NOx_g_kg"] * 1e-3,
        "nvPM_mass_kg": fuel * eedb["EI_nvPM_mass_mg_kg"] * 1e-6,
        "nvPM_number": fuel * eedb["EI_nvPM_num_per_kg"],
    }
    out["total"] = {k: float(np.sum(v)) for k, v in out.items()}
    return out


# ---------------------------------------------------------------------------
# Cruise
# ---------------------------------------------------------------------------
def cruise_mission(origin=cfg.LAX, destination=cfg.JMK, mach=cfg.CRUISE_MACH,
                   level=cfg.GC_CRUISE_LEVEL):
    """
    Cruise conditions of one flight: great-circle distance, cruise pressure
    (GEOS-Chem level midpoint) -> ISA altitude, T, p, speed V = M sqrt(gamma R T)
    and cruise time d / V.
    """
    lat1, lon1 = airport_latlon(origin)
    lat2, lon2 = airport_latlon(destination)
    d = great_circle_distance(lat1, lon1, lat2, lon2)
    p = gc_level_pressure(level)
    z = isa_pressure_altitude(p)
    T, _ = isa(z)
    a = np.sqrt(cfg.GAMMA_AIR * cfg.R_AIR * T)
    V = mach * a
    return {
        "origin": (lat1, lon1), "destination": (lat2, lon2),
        "distance_m": d, "altitude_m": z, "T_K": T, "p_Pa": p,
        "theta": T / cfg.ISA_T0, "delta": p / cfg.ISA_P0,
        "sound_speed_m_s": a, "V_m_s": V, "mach": mach,
        "time_s": d / V,
    }


def cruise_fuel_breguet(mission, m_end=cfg.MASS_END_OF_CRUISE_KG, LD=cfg.LIFT_TO_DRAG,
                        LHV=cfg.FUEL_LHV_J_PER_KG, eta=cfg.ETA_OVERALL):
    """Breguet range equation written from the end-of-cruise mass (T1):
    m_fuel = m_end (exp(c d) - 1), c = g / (L/D * LHV * eta)."""
    c = cfg.G0 / (LD * LHV * eta)
    return m_end * np.expm1(c * mission["distance_m"])


def cruise_fuel(mission, method="breguet", **kwargs):
    """Cruise fuel burn of one flight [kg], using the selected method."""
    return CRUISE_FUEL_METHODS[method](mission, **kwargs)


# ---------------------------------------------------------------------------
# Emission indices (BFFM2)
# ---------------------------------------------------------------------------
def _bffm2_reference_fuel_flow(eedb=cfg.EEDB):
    """EEDB fuel flows with BFFM2 installation corrections [kg/s per engine]."""
    return eedb["fuel_flow_kg_s"] * cfg.BFFM2_INSTALLATION_FACTORS


def sea_level_equivalent_fuel_flow(Wf, theta, delta, mach):
    """BFFM2: W_ff = W_f theta^3.8 / delta exp(0.2 M^2)."""
    return Wf * theta ** 3.8 / delta * np.exp(0.2 * mach ** 2)


def _check_range(W_ff, ff_ref, label):
    if not ff_ref.min() <= W_ff <= ff_ref.max():
        print(f"  WARNING ({label}): W_ff = {W_ff:.3f} kg/s outside EEDB range "
              f"[{ff_ref.min():.3f}, {ff_ref.max():.3f}] -> extrapolated/clipped")


def NOx_EI(Wf, mission, eedb=cfg.EEDB, q=cfg.SPECIFIC_HUMIDITY):
    """
    Cruise NOx emission index [g NO2 / kg fuel] by BFFM2 (T1).
    Wf: actual fuel flow per engine at cruise [kg/s].
    Returns (EI_NOx_cruise, details dict).
    """
    theta, delta, M = mission["theta"], mission["delta"], mission["mach"]
    ff_ref = _bffm2_reference_fuel_flow(eedb)
    W_ff = sea_level_equivalent_fuel_flow(Wf, theta, delta, M)
    _check_range(W_ff, ff_ref, "NOx")
    # log-log fit through the 4 EEDB points (linear between neighbours,
    # linear extrapolation of the end segments in log-log space)
    order = np.argsort(ff_ref)
    x, y = np.log(ff_ref[order]), np.log(eedb["EI_NOx_g_kg"][order])
    lx = np.log(W_ff)
    i = int(np.clip(np.searchsorted(x, lx) - 1, 0, len(x) - 2))
    EI_SL = np.exp(y[i] + (y[i + 1] - y[i]) * (lx - x[i]) / (x[i + 1] - x[i]))
    H = -19.0 * (q - 0.0063)
    EI = EI_SL * (delta ** 1.02 / theta ** 3.3) ** 0.5 * np.exp(H)
    return EI, {"W_ff_kg_s": W_ff, "EI_SL_g_kg": EI_SL, "H": H}


def nvPM_EI_eedb_interp(Wf, mission, eedb=cfg.EEDB):
    """
    Basic nvPM method: EEDB nvPM mass and number EIs interpolated (piecewise
    linear, clipped) at the BFFM2 sea-level-equivalent fuel flow. See config.py.
    Returns (EI_mass [mg/kg], EI_number [#/kg]).
    """
    ff_ref = _bffm2_reference_fuel_flow(eedb)
    W_ff = sea_level_equivalent_fuel_flow(Wf, mission["theta"], mission["delta"],
                                          mission["mach"])
    _check_range(W_ff, ff_ref, "nvPM")
    order = np.argsort(ff_ref)
    EI_mass = np.interp(W_ff, ff_ref[order], eedb["EI_nvPM_mass_mg_kg"][order])
    EI_num = np.interp(W_ff, ff_ref[order], eedb["EI_nvPM_num_per_kg"][order])
    return EI_mass, EI_num


def nvPM_EI(Wf, mission, method="eedb_interp", **kwargs):
    """Cruise nvPM EIs (mass [mg/kg], number [#/kg]) using the selected method."""
    return NVPM_METHODS[method](Wf, mission, **kwargs)


# ---------------------------------------------------------------------------
# Spatial distribution
# ---------------------------------------------------------------------------
def calc_waypoints(lat1, lon1, lat2, lon2, n):
    """n points equally spaced along the great circle (spherical linear
    interpolation), endpoints included. Returns (lat, lon) arrays in degrees,
    lon in [-180, 180)."""
    def to_xyz(lat, lon):
        la, lo = np.radians(lat), np.radians(lon)
        return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    a, b = to_xyz(lat1, lon1), to_xyz(lat2, lon2)
    omega = np.arccos(np.clip(np.dot(a, b), -1.0, 1.0))
    f = np.linspace(0.0, 1.0, n)[:, None]
    pts = (np.sin((1 - f) * omega) * a + np.sin(f * omega) * b) / np.sin(omega)
    lat = np.degrees(np.arcsin(np.clip(pts[:, 2], -1, 1)))
    lon = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    lon = (lon + 180.0) % 360.0 - 180.0
    return lat, lon


def grid_cell_area_km2(res=cfg.GRID_RES_DEG, radius=cfg.EARTH_RADIUS_M):
    """Area of each cell of a global regular lat-lon grid [km2], shape (nlat, nlon)."""
    lat_edges = np.radians(np.arange(-90.0, 90.0 + res / 2, res))
    nlon = int(round(360.0 / res))
    band = (radius / 1e3) ** 2 * np.radians(res) * np.diff(np.sin(lat_edges))
    return np.repeat(band[:, None], nlon, axis=1)


def grid_fuel(lat, lon, fuel_total_kg, alt_m=None, res=cfg.GRID_RES_DEG,
              dz=cfg.GRID_DZ_M, zmax=cfg.GRID_ZMAX_M):
    """
    Distribute fuel along a waypoint path onto a global lat-lon grid,
    proportionally to the great-circle length of each segment (uniform burn
    per km, the basic assumption). Each segment is assigned to the cell of its
    midpoint (segments are ~1 km, much smaller than a cell).
    Grid matches data/Emissions/LONG.nc: lat centres -89.5..89.5, lon -179.5..179.5.
    alt_m=None -> 2D grid, returns (fuel_kg [nlat, nlon], lat_c, lon_c).
    alt_m given (scalar or per waypoint, m) -> 3D grid with dz-thick slices
    from 0 to zmax, returns (fuel_kg [nz, nlat, nlon], z_c, lat_c, lon_c).
    """
    seg_len = great_circle_distance(lat[:-1], lon[:-1], lat[1:], lon[1:])
    # segment midpoints on the sphere: normalised sum of the two unit vectors
    la, lo = np.radians(lat), np.radians(lon)
    xyz = np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=1)
    mid = xyz[:-1] + xyz[1:]
    mid /= np.linalg.norm(mid, axis=1, keepdims=True)
    mlat = np.degrees(np.arcsin(mid[:, 2]))
    mlon = np.degrees(np.arctan2(mid[:, 1], mid[:, 0]))
    nlat, nlon = int(round(180 / res)), int(round(360 / res))
    i = np.clip(np.floor((mlat + 90.0) / res).astype(int), 0, nlat - 1)
    j = np.floor((mlon + 180.0) / res).astype(int) % nlon
    fuel_seg = fuel_total_kg * seg_len / seg_len.sum()
    lat_c = -90.0 + res * (np.arange(nlat) + 0.5)
    lon_c = -180.0 + res * (np.arange(nlon) + 0.5)
    if alt_m is None:
        fuel = np.zeros((nlat, nlon))
        np.add.at(fuel, (i, j), fuel_seg)
        return fuel, lat_c, lon_c
    # 3D: also bin by altitude (segment altitude = mean of its two waypoints)
    alt = np.broadcast_to(np.asarray(alt_m, dtype=float), lat.shape)
    seg_alt = 0.5 * (alt[:-1] + alt[1:])
    nz = int(round(zmax / dz))
    k = np.clip(np.floor(seg_alt / dz).astype(int), 0, nz - 1)
    fuel = np.zeros((nz, nlat, nlon))
    np.add.at(fuel, (k, i, j), fuel_seg)
    z_c = dz * (np.arange(nz) + 0.5)
    return fuel, z_c, lat_c, lon_c


# ---------------------------------------------------------------------------
# Method registries (basic / advanced)
# ---------------------------------------------------------------------------
CRUISE_FUEL_METHODS = {
    "breguet": cruise_fuel_breguet,
    # "poll_schumann": ...   (advanced, set 1)
}
NVPM_METHODS = {
    "eedb_interp": nvPM_EI_eedb_interp,
    # "meem": ...            (advanced, set 1)
}
