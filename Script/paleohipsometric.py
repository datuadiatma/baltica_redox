from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr


def load_paleodem(path_to_nc):
    """Load PaleoDEM netcdf data and extract elevation, lat, and lon.

    Handles both 'lat'/'lon' and 'latitude'/'longitude' coordinate names, and
    drops the duplicate +180 meridian on gridline-registered grids
    """
    ds = xr.open_dataset(path_to_nc)
    lat_name = "lat" if "lat" in ds.coords else "latitude"
    lon_name = "lon" if "lon" in ds.coords else "longitude"

    elev = ds["z"].values.astype(float)
    lat = ds[lat_name].values.astype(float)
    lon = ds[lon_name].values.astype(float)
    ds.close()

    if np.isclose(lon[-1] - lon[0], 360):
        elev, lon = elev[:, :-1], lon[:-1]

    return elev, lat, lon


def calculate_area(elev, lat, lon, R=6.371e8):
    """Calculate cell areas (cm2) assuming a spherical Earth (R in cm).

    A = R^2 * dlon_rad * |sin(lat_north) - sin(lat_south)|
    Cell edges are clipped to +/-90 so polar cells are half-cells.
    """
    dlat = np.abs(np.diff(lat).mean())
    dlon = np.abs(np.diff(lon).mean())

    if not np.allclose(np.abs(np.diff(lat)), dlat) or not np.allclose(np.abs(np.diff(lon)), dlon):
        raise ValueError("Grid is not regularly spaced; cell-area formula assumes it is.")

    dlon_rad = np.radians(dlon)
    lat_south = np.radians(np.clip(lat - dlat / 2, -90, 90))
    lat_north = np.radians(np.clip(lat + dlat / 2, -90, 90))

    cell_area_1d = R**2 * dlon_rad * np.abs(np.sin(lat_north) - np.sin(lat_south))
    return np.broadcast_to(cell_area_1d[:, np.newaxis], elev.shape)


def make_depth_grid(zmax, breaks=(0, 300), steps=(1, 10)):
    """Variable-resolution depth grid from 0 to zmax (m, positive down).

    breaks: start depth of each zone; the last zone ends at zmax.
    steps:  grid spacing within each zone (same length as breaks).
    Default: 1 m spacing from 0-300 m, 10 m spacing from 300 m to zmax.
    zmax is always included so the curve reaches total ocean area.
    """
    if len(breaks) != len(steps):
        raise ValueError("breaks and steps must have the same length.")

    zones = [(b, s) for b, s in zip(breaks, steps) if b < zmax]
    edges = [b for b, _ in zones] + [zmax]
    pieces = [np.arange(a, b, s) for (a, s), b in zip(zones, edges[1:])]
    return np.unique(np.concatenate(pieces + [[zmax]]))


def hypsometry(elev, cell_areas, depths):
    """Cumulative seafloor area shallower than each depth (cm2).

    Exact at every requested depth: cells are sorted by depth once and their
    areas cumulatively summed, so no interpolation between bins is needed.

    elev:   2D elevation (m, negative = below sea level)
    depths: 1D array of positive depths (m) at which to evaluate
    """
    depth = -np.asarray(elev, dtype=float).ravel()
    w = np.asarray(cell_areas, dtype=float).ravel()

    ok = np.isfinite(depth) & (depth > 0)
    depth, w = depth[ok], w[ok]

    order = np.argsort(depth)
    depth_sorted = depth[order]
    cum_area = np.concatenate([[0.0], np.cumsum(w[order])])

    # number of cells with depth <= d -> index into cum_area
    idx = np.searchsorted(depth_sorted, depths, side="right")

    return pd.DataFrame({
        "Absolute Depth, Z (m)": depths,
        "Area Above Depth (cm2)": cum_area[idx],
    })


def densify_steps(Z, A, max_frac=0.002):
    """Fill large area jumps in a hypsometric curve by linear interpolation.

    PALEOMAP bathymetry puts large areas at single depth values, so the
    cumulative curve has jumps (e.g. shelf ~150-190 m, abyssal ~3450-3500 m).
    Flat plateaus (depth rows with no new area) are dropped first, then any
    jump larger than max_frac * total area is filled with points interpolated
    linearly in both depth and area across the empty depth range before it.
    This assumes the seafloor in each jump is spread evenly over that range
    (same idea as the original manual-segment script, applied automatically).

    Z, A: 1D arrays, depth (m, increasing) and cumulative area (cm2)
    max_frac: largest allowed area step, as a fraction of total area

    Returns new (Z, A) arrays, both strictly increasing.
    """
    Z = np.asarray(Z, dtype=float)
    A = np.asarray(A, dtype=float)

    # Drop flat plateaus so each gap spans the empty depth range
    keep = np.r_[True, np.diff(A) > 0]
    Z, A = Z[keep], A[keep]

    step = max_frac * A.max()
    Zs, As = [Z[0]], [A[0]]
    for i in range(1, len(Z)):
        dA = A[i] - A[i - 1]
        if dA > step:
            n = int(np.ceil(dA / step)) + 1
            Zs.extend(np.linspace(Z[i - 1], Z[i], n)[1:-1])
            As.extend(np.linspace(A[i - 1], A[i], n)[1:-1])
        Zs.append(Z[i])
        As.append(A[i])
    return np.array(Zs), np.array(As)


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parents[1] / "Data/paleodem"

    MAX_FRAC = 0.002  # max area step as fraction of total ocean area

    dataset = {
        "Late Cambrian": data_dir / "490Ma.nc",
        "Early Ordovician": data_dir / "480Ma.nc",
        "Middle Ordovician": data_dir / "460Ma.nc",
    }

    R = 6.371e8  # cm
    sphere_area = 4 * np.pi * R**2

    for name, path in dataset.items():
        print(f"Processing {name} ({path.name})")
        elev, lat, lon = load_paleodem(path)
        cell_areas = calculate_area(elev, lat, lon, R=R)

        zmax = float(-np.nanmin(elev))
        depths = make_depth_grid(zmax)
        df = hypsometry(elev, cell_areas, depths)

        # Sanity checks
        grid_total = cell_areas.sum()
        ocean_total = df["Area Above Depth (cm2)"].iloc[-1]
        print(f"  grid area / 4*pi*R^2 = {grid_total / sphere_area:.5f}")
        print(f"  ocean area = {ocean_total:.3e} cm2 "
              f"({100 * ocean_total / sphere_area:.1f}% of Earth), max depth = {zmax:.0f} m")
        n_levels = np.unique(elev[elev < 0]).size
        print(f"  distinct ocean depth values in DEM: {n_levels}")

        stem = name.replace(" ", "")
        file_output = data_dir / (stem + "_hipso.csv")
        df.to_csv(file_output, index=False)
        print(f"  saved {file_output.name} ({len(df)} rows)")

        fig, ax = plt.subplots()
        ax.plot(df["Area Above Depth (cm2)"], -df["Absolute Depth, Z (m)"],
                "k.", ms=3, label="exact (DEM)")

        Zd, Ad = densify_steps(df["Absolute Depth, Z (m)"].to_numpy(),
                               df["Area Above Depth (cm2)"].to_numpy(),
                               max_frac=MAX_FRAC)
        df_d = pd.DataFrame({"Absolute Depth, Z (m)": Zd,
                             "Area Above Depth (cm2)": Ad})
        out = data_dir / f"{stem}_hipso_spread.csv"
        df_d.to_csv(out, index=False)
        print(f"  saved {out.name} ({len(df_d)} rows)")
        ax.plot(Ad, -Zd, "-", lw=1, label="densified")

        ax.set_xlabel("Area above depth (cm$^2$)")
        ax.set_ylabel("Depth (m)")
        ax.set_title(name)
        ax.legend()
        plt.show()