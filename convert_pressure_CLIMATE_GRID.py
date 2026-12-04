#!/usr/bin/env python3

"""
CONVERT CLIMATE_GRID PRESSURE TO SURFACE PRESSURE

Script to convert the CLIMATE_GRID mean sea level pressure (PRESSURE) into
surface (station level) pressure (SURFACE_PRESSURE), using the daily average
temperature (TEMP_AVG) and the pixel altitude (ALTITUDE).

The conversion follows the PL/SQL function PRESSURE_STATION_LEVEL of the RMI
Oracle database:

    p_surface = mslp / 10 ** (altitude / (67.445 * T))

with T the temperature in K and altitude in m (barometric formula, 67.445 ~ R_d * ln(10) / g).

Input (all on the LAMBERT2008 grid, in data_dir):
    PRESSURE_CLIMATE_GRID_<y0>_<y1>_daily.nc   (preprocess_CLIMATE_GRID.py)
    TEMP_AVG_CLIMATE_GRID_<y0>_<y1>_daily.nc   (preprocess_CLIMATE_GRID.py)
    ALTITUDE_CLIMATE_GRID_static.nc            (extract_altitude_CLIMATE_GRID.py)
Output:
    SURFACE_PRESSURE_CLIMATE_GRID_<y0>_<y1>_daily.nc, with the same grid, lat/lon,
    bounds and fill value as the input files. It can be remapped with
    remap_CLIMATE_GRID_to_latlon.py.

! Run after preprocess_CLIMATE_GRID.py: that script deletes all .nc files in data_dir.
"""

import os
import numpy as np
import xarray as xr
from pathlib import Path
from datetime import date

# User settings
data_dir = "/mnt/HDS_CLIMATE/CLIMATE/CLIMATE_GRID/"
dataset = "CLIMATE_GRID"
variable = "SURFACE_PRESSURE"


def find_file(variable):
    """Return the name of the single daily netcdf file of a variable in data_dir.

    The years in the filename depend on the data (first and last year with values),
    so the file is searched for instead of constructed.
    """
    files = list(Path(data_dir).glob(f"{variable}_{dataset}_*_daily.nc"))
    assert len(files) == 1, f"Expected one {variable} file in {data_dir}, found {len(files)}"
    return files[0].name


filename_mslp = find_file("PRESSURE")
filename_temp = find_file("TEMP_AVG")
filename_alt = f"ALTITUDE_{dataset}_static.nc"


def pressure_station_level(mslp, temp, altitude):
    """Convert mean sea level pressure to station (surface) level pressure.

    Python version of the PL/SQL function PRESSURE_STATION_LEVEL in the RMI
    Oracle database. Missing values (NaN) in any input give NaN in the output.

    Args:
        mslp (array-like): mean sea level pressure (output has the same unit, e.g. hPa).
        temp (array-like): air temperature in degC or K. As in the PL/SQL
                           function, values < 220 are taken to be degC.
        altitude (array-like): altitude in m.
    Returns:
        array-like: pressure at the given altitude, same unit as mslp.
    """
    tempk = xr.where(temp < 220, temp + 273.15, temp)
    # alternative (commented out in the PL/SQL function):
    # mslp * np.exp(-altitude / (tempk * 29.263))
    return mslp / 10 ** (altitude / (67.445 * tempk))


# ---------------------------------------
# Load input data
# (mask_and_scale converts the -9e33 fill value to NaN; decode_coords=False keeps
# lat/lon as data variables, so the output has the same structure as the input files)
ds_mslp = xr.open_dataset(data_dir + filename_mslp, decode_coords=False)
ds_temp = xr.open_dataset(data_dir + filename_temp, decode_coords=False)
ds_alt = xr.open_dataset(data_dir + filename_alt, decode_coords=False)

# Safety checks: all files must be on the same grid
for ds_check, name in [(ds_temp, filename_temp), (ds_alt, filename_alt)]:
    assert np.allclose(ds_check["x"], ds_mslp["x"]) and np.allclose(
        ds_check["y"], ds_mslp["y"]
    ), f"Grid of {name} differs from {filename_mslp}"

# Only keep days present in both pressure and temperature
mslp, temp = xr.align(ds_mslp["PRESSURE"], ds_temp["TEMP_AVG"], join="inner")
if len(mslp["time"]) < len(ds_mslp["time"]):
    print(
        f"Warning: {len(ds_mslp['time']) - len(mslp['time'])} days of PRESSURE without TEMP_AVG are dropped"
    )

# ---------------------------------------
# Convert to surface pressure
print(f"Converting PRESSURE to {variable}")
surface_pressure = pressure_station_level(mslp, temp, ds_alt["ALTITUDE"])

# Keep the grid variables (lat/lon and bounds) of the pressure file
ds = ds_mslp[["lat", "lon", "lat_bounds", "lon_bounds"]].copy()
ds[variable] = surface_pressure.transpose("time", "y", "x")
ds[variable].attrs = dict(
    long_name="surface pressure",
    standard_name="surface_air_pressure",
    description="Daily surface pressure, derived from sea level pressure (PRESSURE), "
    "daily average temperature (TEMP_AVG) and pixel altitude (ALTITUDE) following "
    "PRESSURE_STATION_LEVEL: PRESSURE / 10**(ALTITUDE / (67.445 * TEMP_AVG[K]))",
    units=ds_mslp["PRESSURE"].attrs["units"],
    coordinates="lat lon",  # necessary for remapping by cdo
)

# Global attributes
ds.attrs = {
    "creation_date": date.today().strftime("%d-%m-%Y"),
    "creators": "Ghilain N., Van Schaeybroeck B., Vanderkelen I.",
    "contact": "inne.vanderkelen@meteo.be",
    "version": "1.1",
    "affiliation": "Royal Meteorological Institute of Belgium",
    "projection": ds_mslp.attrs["projection"],
    "source": f"{filename_mslp}, {filename_temp}, {filename_alt}",
}

# Finite fill value instead of NaN, so CDO remapping does not propagate NaNs
# (see preprocess_CLIMATE_GRID.py)
fillval = -9e33
encoding = {
    "time": {"dtype": "int32"},
    variable: {"_FillValue": fillval},
    "lat": {"_FillValue": fillval},
    "lon": {"_FillValue": fillval},
    "lat_bounds": {"_FillValue": fillval},
    "lon_bounds": {"_FillValue": fillval},
}

dates = ds["time"].to_index()
filename_out = f"{variable}_{dataset}_{dates.year.min()}_{dates.year.max()}_daily.nc"

# Load into memory before closing the input files
ds = ds.load()
for ds_in in [ds_mslp, ds_temp, ds_alt]:
    ds_in.close()

if os.path.exists(data_dir + filename_out):
    os.remove(data_dir + filename_out)
ds.to_netcdf(data_dir + filename_out, encoding=encoding)
print(f"Saved as: {data_dir + filename_out}")
