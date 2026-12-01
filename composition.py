"""
Set 2 -- Atmospheric composition (QAEI coursework), basic method.

Pre-computed GEOS-Chem High Performance (C48 cubed-sphere) responses to a
reference 28.1 Gg/yr NOx emission on the route, scaled linearly to the
airline's NOx (QAEI Tutorial 2; specification Appendices B and C).

Cubed-sphere arrays: surface fields [6, 48, 48] = [face, y, x];
3D fields [72, 6, 48, 48] = [level, face, y, x].
"""

import os

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import cartopy.crs as ccrs

import config as cfg


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load_gc_data(data_dir, airline="long"):
    """Load the GEOS-Chem case and baseline archives, the C48 grid and the
    2015 population. Returns a dict."""
    gc_dir = os.path.join(data_dir, "GC_Output")
    case = np.load(os.path.join(gc_dir, f"{airline}_data_v2.npz"))
    base = np.load(os.path.join(gc_dir, "base_data_v2.npz"))
    grid = xr.open_dataset(os.path.join(gc_dir, "c48_grid.nc4")).load()
    pop = xr.open_dataset(os.path.join(gc_dir, "Population_2015_c48.nc"))
    population = np.squeeze(pop["pop"].values)          # people per cell, [6, 48, 48]
    pop.close()
    keys = ("mean_sfc_O3", "mean_sfc_PM", "mean_global_O3", "mean_global_air_mass", "cs_area")
    return {
        "case": {k: case[k].astype(float) for k in keys},
        "base": {k: base[k].astype(float) for k in keys},
        "grid": grid,
        "population": population,
    }


def scale_factor(annual_NOx_kg):
    """Linear scaling of the GEOS-Chem response: f = NOx / 28.1 Gg (NO2 basis)."""
    return annual_NOx_kg / cfg.GC_REF_NOX_KG


# ---------------------------------------------------------------------------
# Responses
# ---------------------------------------------------------------------------
def calc_composition(gc, f):
    """
    Changes attributable to the airline, scaled by f:
      dO3_global_Tg : change in global O3 burden [Tg]
      dO3_sfc       : surface O3 change [mol/mol], [6, 48, 48]
      dPM_sfc       : surface PM2.5 change [ug/m3], [6, 48, 48]
      dO3_column_DU : change in global-mean O3 column [DU]
    """
    c, b = gc["case"], gc["base"]
    dO3_mass = f * (c["mean_global_O3"] - b["mean_global_O3"])       # kg, [72, 6, 48, 48]
    dO3_global_kg = dO3_mass.sum()
    earth_area = c["cs_area"].sum()                                   # m2
    dO3_column_DU = dO3_global_kg / cfg.M_O3_KG_MOL / earth_area / cfg.DU_MOL_M2
    return {
        "f": f,
        "dO3_global_Tg": dO3_global_kg / 1e9,
        "dO3_sfc": f * (c["mean_sfc_O3"] - b["mean_sfc_O3"]),
        "dPM_sfc": f * (c["mean_sfc_PM"] - b["mean_sfc_PM"]),
        "dO3_column_DU": dO3_column_DU,
    }


def calc_exposure(delta, population):
    """Population-weighted mean change: sum(P * d_chi) / sum(P)."""
    return float(np.sum(population * delta) / np.sum(population))


def composition_summary(gc, f):
    """calc_composition + population-weighted exposures in the units used
    downstream (O3 in ppbv and pptv, PM2.5 in ug/m3 and ng/m3)."""
    comp = calc_composition(gc, f)
    pop = gc["population"]
    exp_O3 = calc_exposure(comp["dO3_sfc"], pop)        # mol/mol
    exp_PM = calc_exposure(comp["dPM_sfc"], pop)        # ug/m3
    area = gc["case"]["cs_area"]
    comp.update({
        "exposure_O3_ppbv": exp_O3 * 1e9,
        "exposure_O3_pptv": exp_O3 * 1e12,
        "exposure_PM_ug_m3": exp_PM,
        "exposure_PM_ng_m3": exp_PM * 1e3,
        "area_mean_O3_pptv": float(np.sum(area * comp["dO3_sfc"]) / area.sum() * 1e12),
        "area_mean_PM_ng_m3": float(np.sum(area * comp["dPM_sfc"]) / area.sum() * 1e3),
    })
    return comp


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def plot_sfc_cs(grid_data, plot_data, label: str = 'Data'):
    # Copied verbatim from the coursework specification, Appendix C.
    # grid_data should be an xarray dataset, and can be created by running
    # grid_data = xr.open_dataset('GC_Output/c48_grid.nc')
    # plot_data must have dimensions [6, N, N] where N is the resolution of
    # the cubed-sphere grid (usually 48, a.k.a. a C48 grid)
    # label is optional
    cs_lons = grid_data['lon'].values
    cs_lats = grid_data['lat'].values
    # Generate a set of axes using a geographical projection
    f, ax = plt.subplots(1, 1, figsize=(8, 8), subplot_kw={'projection': ccrs.PlateCarree()})
    # Prepare to store the result of plotting each of the six faces
    im_vec = []
    clim = [np.inf, -np.inf]
    # Iterate over the six faces
    for i_f in range(6):
        # Plot just the data on this face, using this face's lat/lon data
        im = ax.pcolormesh(cs_lons[i_f, ...], cs_lats[i_f, ...], plot_data[i_f, ...])
        im_vec.append(im)
        # If necessary, expand the color bar limits based on what was on this face
        im_clim = im.get_clim()
        clim[0] = min(clim[0], im_clim[0])
        clim[1] = max(clim[1], im_clim[1])
    # Make the color limits symmetrical
    clim = np.array([-1, 1]) * np.max(np.abs(clim))
    # Update the color limits (and colormap) on each of the six faces
    for im in im_vec:
        im.set_cmap('RdBu_r')
        im.set_clim(clim)
    cb = plt.colorbar(im, ax=ax, orientation='horizontal')
    cb.set_label(label)
    ax.coastlines()
    return f, ax, im_vec, cb


def plot_composition_map(grid, field, label, title, path):
    """Save a surface map with plot_sfc_cs (unchanged), plus a title and two
    rendering fixes that do not change the data shown."""
    fig, ax, im_vec, cb = plot_sfc_cs(grid, field, label=label)
    # Fix 1: cartopy draws grid cells that straddle the antimeridian in a
    # separate collection; set_clim() is forwarded to it but set_cmap() is not
    # (cartopy 0.26), so those cells stayed in the default viridis colours.
    for im in im_vec:
        wrapped = getattr(im, "_wrapped_collection_fix", None)
        if wrapped is not None:
            wrapped.set_cmap(im.get_cmap())
    # Fix 2: the 8x8 in figure leaves a large gap between the 2:1 map and the
    # colour bar; move the colour bar just below the map.
    fig.canvas.draw()
    pos = ax.get_position()
    cb.ax.set_position([pos.x0 + 0.1 * pos.width, pos.y0 - 0.07, 0.8 * pos.width, 0.025])
    ax.set_title(title, fontsize=11)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
