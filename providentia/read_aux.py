""" Auxiliary reading functions """

import datetime
from glob import glob
import json
import os
import sys

import bisect
import cftime
from netCDF4 import Dataset, num2date, chartostring
import numpy as np
import pandas as pd
import re
import socket
import yaml

from providentia.auxiliar import CURRENT_PATH, get_conversion_factor, join, TIMESTEPS_PER_DAY
from providentia.warnings_prv import show_message

_CFTIME_CLASS = {
    "standard": cftime.DatetimeGregorian,
    "gregorian": cftime.DatetimeGregorian,
    "proleptic_gregorian": cftime.DatetimeProlepticGregorian,
    "julian": cftime.DatetimeJulian,
    "noleap": cftime.DatetimeNoLeap,
    "365_day": cftime.DatetimeNoLeap,
    "all_leap": cftime.DatetimeAllLeap,
    "366_day": cftime.DatetimeAllLeap,
    "360_day": cftime.Datetime360Day,
}

# initialise dictionary for storing pointers to shared memory variables in read step
shared_memory_vars = {}

PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])

# load the defined models paths
interp_models = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "interp_models.yaml"))
)

def write_json_file(path, data):
    """
    Writes data to a JSON file all at once, so that other processes reading it
    at the same time always get a complete file.

    Parameters
    ----------
    path : str
        Path of the JSON file.
    data : dict
        Data to write.
    """

    # the temporary file name is unique to this process, also across nodes of a machine
    temporary_path = f"{path}.{socket.gethostname()}.{os.getpid()}.tmp"
    with open(temporary_path, "w") as json_file:
        json.dump(data, json_file, indent=4)
    os.replace(temporary_path, path)

def drop_nans(data):
    """
    Returns a 1D numpy array with all NaN values removed.

    Parameters
    ----------
    data : numpy.ndarray or pandas.Series
        The input data containing potential NaN values.

    Returns
    -------
    numpy.ndarray
        A filtered 1D array containing only valid numerical values.
    """
    return data[~pd.isnull(data)]


def init_shared_vars_read_netcdf_data(
    data_in_memory,
    data_in_memory_shape,
    ghost_data_in_memory,
    ghost_data_in_memory_shape,
    timestamp_array,
    qa,
    flags,
):
    """
    Initialises worker processes by granting access to shared memory variables before parallel NetCDF reading.

    Parameters
    ----------
    data_in_memory : multiprocessing.RawArray
        Shared memory buffer for storing the primary scientific data.
    data_in_memory_shape : tuple
        The dimensions of the primary data array.
    ghost_data_in_memory : multiprocessing.RawArray
        Shared memory buffer for storing metadata or GHOST-specific processed data.
    ghost_data_in_memory_shape : tuple
        The dimensions of the GHOST data array.
    timestamp_array : multiprocessing.RawArray
        Shared memory buffer containing the temporal coordinates for the data.
    qa : multiprocessing.RawArray
        Shared memory buffer for Quality Assurance scores.
    flags : multiprocessing.RawArray
        Shared memory buffer for data quality flags.
    """

    shared_memory_vars["data_in_memory"] = data_in_memory
    shared_memory_vars["data_in_memory_shape"] = data_in_memory_shape
    shared_memory_vars["ghost_data_in_memory"] = ghost_data_in_memory
    shared_memory_vars["ghost_data_in_memory_shape"] = ghost_data_in_memory_shape
    shared_memory_vars["timestamp_array"] = timestamp_array
    shared_memory_vars["qa"] = qa
    shared_memory_vars["flag"] = flags


def read_netcdf_data(tuple_arguments):
    """
    Handles the reading and filtering of observational or model netCDF data.

    Parameters
    ----------
    tuple_arguments : tuple
        A collection of arguments including file paths, station references, species names,
        shared memory handles, and quality control settings.

    Returns
    -------
    numpy.ndarray or list or None
        Returns a structured metadata array if reading observations; an empty list if no
        stations are found; or None for model data or missing files.
    """

    # assign arguments from tuple to variables
    (
        relevant_file,
        station_references,
        station_names,
        speci,
        observations_data_label,
        data_label,
        data_labels,
        reading_ghost,
        ghost_data_vars_to_read,
        metadata_dtype,
        metadata_vars_to_read,
        logger,
        default_qa,
        filter_read,
        network,
        forecast_indices,
    ) = tuple_arguments

    # wrap shared arrays as numpy arrays to more easily manipulate the data
    data_in_memory = np.frombuffer(
        shared_memory_vars["data_in_memory"], dtype=np.float32
    ).reshape(shared_memory_vars["data_in_memory_shape"][:])
    if (reading_ghost or network == "actris/actris") & (
        data_label == observations_data_label
    ):
        qa = np.frombuffer(shared_memory_vars["qa"], dtype=np.uint8)
        flags = np.frombuffer(shared_memory_vars["flag"], dtype=np.uint8)
        if reading_ghost:
            if not filter_read:
                ghost_data_in_memory = np.frombuffer(
                    shared_memory_vars["ghost_data_in_memory"], dtype=np.float32
                ).reshape(shared_memory_vars["ghost_data_in_memory_shape"][:])
    timestamp_array = np.frombuffer(
        shared_memory_vars["timestamp_array"], dtype=np.int64
    )

    # read netCDF frame
    ncdf_root = Dataset(relevant_file, mode="r")

    # get file time as integer timestamp
    time_var = ncdf_root.variables["time"]
    file_timestamp = time_var_to_asi8(time_var)

    # get valid file time indices (i.e. those times in active full time array)
    valid_file_time_indices = np.where(
        np.logical_and(
            file_timestamp >= timestamp_array[0], file_timestamp <= timestamp_array[-1]
        )
    )[0]

    # get indices relative to active full timestamp array
    full_array_time_indices = np.searchsorted(
        timestamp_array, file_timestamp[valid_file_time_indices]
    )

    # get all station references in file (do little extra work to get non-GHOST observational station references)
    if (not reading_ghost) & (data_label == observations_data_label):
        if "station_reference" in ncdf_root.variables:
            station_reference_var = "station_reference"
        elif "station_code" in ncdf_root.variables:
            station_reference_var = "station_code"
        elif "station_name" in ncdf_root.variables:
            station_reference_var = "station_name"
        else:
            error = "Error: {} cannot be read because it has no station_name.".format(
                relevant_file
            )
            logger.error(error)
            sys.exit(1)

        meta_shape = ncdf_root[station_reference_var].shape
        file_station_references = ncdf_root[station_reference_var][:]
        meta_val_dtype = np.array([file_station_references[0]]).dtype

        if len(meta_shape) == 2:
            if meta_val_dtype == np.dtype(object):
                file_station_references = np.array(
                    ["".join(val) for val in file_station_references]
                )
            else:
                file_station_references = chartostring(file_station_references)

    # GHOST and interpolated model data
    else:
        file_station_references = ncdf_root["station_reference"][:]

    # get indices of all non-NaN stations (can be NaN for some non-GHOST files)
    refs = np.asarray(file_station_references).astype(str)
    original_indices = np.arange(refs.size, dtype=np.int32)
    mask_not_nan = np.char.lower(refs) != "nan"
    refs_non_nan = refs[mask_not_nan]
    non_nan_original_indices = original_indices[mask_not_nan]

    # get indices of file station station references that are contained in all unique station references array
    station_ref_set = set(station_references)
    mask_present = np.fromiter(
        (r in station_ref_set for r in refs_non_nan),
        dtype=bool,
        count=len(refs_non_nan),
    )
    matched_filtered_indices = np.where(mask_present)[0]
    current_file_station_indices = non_nan_original_indices[matched_filtered_indices]

    # for all unique station references that are contained within file station references array
    # get the index of the station reference in the unique station references array
    station_to_index = {ref: i for i, ref in enumerate(station_references)}
    valid_refs = refs_non_nan[matched_filtered_indices]
    full_array_station_indices = np.fromiter(
        (station_to_index[r] for r in valid_refs), dtype=np.int32, count=len(valid_refs)
    )

    # if have zero current_file_station_indices in all unique station references,
    # then check if it is because of old-style of Providentia-interpolation output,
    # where all station_references were for 'station_name'
    if (data_label != observations_data_label) & (
        len(current_file_station_indices) == 0
    ):
        # get indices of file station station references that are contained in all unique station references array
        current_file_station_indices = np.where(
            np.in1d(file_station_references, station_names)
        )[0]

        # for all unique station references that are contained within file station references array
        # get the index of the station reference in the unique station references array
        index = np.argsort(station_names)
        sorted_station_names = station_names[index]
        sorted_index = np.searchsorted(
            sorted_station_names, file_station_references[current_file_station_indices]
        )
        full_array_station_indices = np.take(index, sorted_index, mode="clip")

    # if still have zero current_file_station_indices in all unique station references (can happen due to station colocation)
    # then return from function without reading
    if len(current_file_station_indices) == 0:
        # return empty metadata list if reading observations
        if (data_label == observations_data_label) & (not filter_read):
            return []
        else:
            return

    # get first and last station index for current file to read only relevant subset of data,
    # and adjust current_file_station_indices to be relative to subset of data to read
    fsi = current_file_station_indices[0]
    lsi = current_file_station_indices[-1] + 1
    current_file_station_indices_adjusted = current_file_station_indices - fsi

    # read observations
    if data_label == observations_data_label:
        # read species variable
        # GHOST
        if reading_ghost:
            # if need to filter by qa load non-filtered array, otherwise load prefiltered array (if available)
            if (default_qa) & (
                "{}_prefiltered_defaultqa".format(speci)
                in list(ncdf_root.variables.keys())
            ):
                species_data = ncdf_root["{}_prefiltered_defaultqa".format(speci)][
                    fsi:lsi, valid_file_time_indices
                ]
                species_data = species_data[current_file_station_indices_adjusted]
                # set read_qa to False to not filter by them
                read_qa = False
            else:
                species_data = ncdf_root[speci][fsi:lsi,
                                                valid_file_time_indices]
                species_data = species_data[current_file_station_indices_adjusted]
                read_qa = True
        # non-GHOST
        else:
            # transpose array to swap station and time dimensions
            if ncdf_root[speci].dimensions == ("time", "station"):
                species_data = ncdf_root[speci][valid_file_time_indices, fsi:lsi].T
                species_data = species_data[current_file_station_indices_adjusted]
            # do not transpose
            else:
                species_data = ncdf_root[speci][fsi:lsi,
                                                valid_file_time_indices]
                species_data = species_data[current_file_station_indices_adjusted]

            # if network is actris then read qa
            if network == "actris/actris":
                read_qa = True

        # reading GHOST data?
        if reading_ghost:
            # read GHOST data variables
            if not filter_read:
                for ghost_data_var_ii, ghost_data_var in enumerate(
                    ghost_data_vars_to_read
                ):
                    ghost_data = ncdf_root[ghost_data_var][
                        fsi:lsi, valid_file_time_indices
                    ]
                    ghost_data = ghost_data[current_file_station_indices_adjusted]
                    ghost_data_in_memory[
                        ghost_data_var_ii,
                        full_array_station_indices[:, np.newaxis],
                        full_array_time_indices[np.newaxis, :],
                    ] = ghost_data

        if (reading_ghost) or (network == "actris/actris"):
            # if some qa flags selected then screen observations
            if read_qa:
                if len(qa) > 0:
                    # screen out observations which are associated with any of the selected qa flags
                    qa_data = ncdf_root["qa"][fsi:lsi,
                                              valid_file_time_indices, :]
                    qa_data = qa_data[current_file_station_indices_adjusted]
                    species_data[np.isin(qa_data, qa).any(axis=2)] = np.nan

            # if some data provider flags selected then screen observations
            if len(flags) > 0:
                # screen out observations which are associated with any of the selected data provider flags
                flag_data = ncdf_root["flag"][fsi:lsi,
                                              valid_file_time_indices, :]
                flag_data = flag_data[current_file_station_indices_adjusted]
                species_data[np.isin(flag_data, flags).any(axis=2)] = np.nan

        # write filtered species data to shared file data
        data_in_memory[
            data_labels.index(observations_data_label),
            full_array_station_indices[:, np.newaxis],
            full_array_time_indices[np.newaxis, :],
        ] = species_data

        # get file metadata
        if not filter_read:
            file_metadata = np.full(
                (len(station_references), 1), np.nan, dtype=metadata_dtype
            )
            for meta_var in metadata_vars_to_read:
                # do extra work for non-GHOST data
                if not reading_ghost:
                    # get correct variable name for .nc
                    if meta_var == "longitude":
                        if "longitude" in ncdf_root.variables:
                            meta_var_nc = "longitude"
                        else:
                            meta_var_nc = "lon"
                    elif meta_var == "latitude":
                        if "latitude" in ncdf_root.variables:
                            meta_var_nc = "latitude"
                        else:
                            meta_var_nc = "lat"
                    elif meta_var == "altitude":
                        if "altitude" in ncdf_root.variables:
                            meta_var_nc = "altitude"
                        else:
                            meta_var_nc = "alt"
                    elif meta_var == "station_reference":
                        if "station_reference" in ncdf_root.variables:
                            meta_var_nc = "station_reference"
                        elif "station_code" in ncdf_root.variables:
                            meta_var_nc = "station_code"
                        elif "station_name" in ncdf_root.variables:
                            meta_var_nc = "station_name"
                    elif meta_var == "area_classification":
                        if "area_classification" in ncdf_root.variables:
                            meta_var_nc = "area_classification"
                        else:
                            meta_var_nc = "station_area"
                    elif meta_var == "station_classification":
                        if "station_classification" in ncdf_root.variables:
                            meta_var_nc = "station_classification"
                        else:
                            meta_var_nc = "station_type"
                    else:
                        meta_var_nc = meta_var

                    # check meta variable is in netCDF
                    if meta_var_nc not in ncdf_root.variables:
                        continue

                    # get metadata
                    meta_shape = ncdf_root[meta_var_nc].shape
                    meta_val = ncdf_root[meta_var_nc][fsi:lsi]
                    meta_val = meta_val[current_file_station_indices_adjusted]
                    meta_val_dtype = np.array([meta_val[0]]).dtype

                    # do str formatting where neccessary
                    if meta_val_dtype not in [
                        np.int8,
                        np.int16,
                        np.int32,
                        np.int64,
                        np.uint8,
                        np.uint16,
                        np.uint32,
                        np.uint64,
                        np.float16,
                        np.float32,
                        np.float64,
                    ]:
                        if len(meta_shape) == 2:
                            if meta_val_dtype == np.dtype(object):
                                meta_val = np.array(
                                    ["".join(val) for val in meta_val])
                            else:
                                meta_val = chartostring(meta_val)

                    # do str formatting (capitalisation) to the metadata
                    if isinstance(meta_val, str):
                        meta_val = np.char.capitalize(meta_val)

                # GHOST metadata
                else:
                    meta_var_nc = meta_var

                    # check meta variable is in netCDF
                    if meta_var_nc not in ncdf_root.variables:
                        continue

                    # get metadata
                    meta_val = ncdf_root[meta_var_nc][fsi:lsi]
                    meta_val = meta_val[current_file_station_indices_adjusted]

                # put metadata in array
                file_metadata[meta_var][full_array_station_indices,
                                        0] = meta_val

    # model data
    else:
        # determine if data is structured as forecast data or not
        if "forecast_day" in ncdf_root[speci].dimensions:
            have_forecast = True
            # if so, check what type of forecast data
            # check if have daily forecast set
            daily_forecast = np.any(
                [True for data_label in data_labels if "-daily" in data_label]
            )
            # check if have combined forecast set
            combined_forecast = np.any(
                [True for data_label in data_labels if "-combined" in data_label]
            )
            # check if have day forecast set
            day_forecast = np.any(
                [True for data_label in data_labels if "-day" in data_label]
            )
        # data is not structured as forecast
        else:
            have_forecast = False

        # if have no passed forecast indices, then take first day preferentially (if data is structured as forecast data)
        if len(forecast_indices) == 0:
            forecast_indices = np.array([0], dtype=np.int32)

        # iterate through forecast indices
        for forecast_index in forecast_indices:
            # if want a specific forecast day, and it is available in the netCDF, then take it
            if have_forecast:
                # daily forecast
                if daily_forecast:
                    data_label_forecast = add_forecast_suffix(
                        data_label, "daily{}".format(forecast_index + 1)
                    )
                # combined forecast
                elif combined_forecast:
                    data_label_forecast = add_forecast_suffix(
                        data_label, "combined{}".format(forecast_index + 1)
                    )
                # N day forecast
                elif day_forecast:
                    data_label_forecast = add_forecast_suffix(
                        data_label, "day{}".format(forecast_index + 1)
                    )
                else:
                    data_label_forecast = data_label
                relevant_data = ncdf_root[speci][
                    fsi:lsi, valid_file_time_indices, forecast_index
                ]
                relevant_data = relevant_data[current_file_station_indices_adjusted]

            # else if forecast day not available in the netCDF, then just take the data as it is
            else:
                relevant_data = ncdf_root[speci][fsi:lsi,
                                                 valid_file_time_indices]
                relevant_data = relevant_data[current_file_station_indices_adjusted]
                data_label_forecast = data_label

            # mask out fill values for parameter field
            relevant_data[relevant_data.mask] = np.nan

            # put data in array
            data_in_memory[
                data_labels.index(data_label_forecast),
                full_array_station_indices[:, np.newaxis],
                full_array_time_indices[np.newaxis, :],
            ] = relevant_data

    # close netCDF
    ncdf_root.close()

    # return metadata if reading observations
    if (data_label == observations_data_label) & (not filter_read):
        return file_metadata


def read_netcdf_metadata(tuple_arguments):
    """
    Extracts basic metadata from an observational NetCDF file.

    Parameters
    ----------
    tuple_arguments : tuple
        A collection containing the file path to be read, a boolean indicating if it is a GHOST
        format file, and a logger instance for error reporting.

    Returns
    -------
    list
        A list of NumPy arrays or lists containing the extracted metadata for
        'station_reference', 'longitude', 'latitude', 'station_name', and 'measurement_altitude'.
    """

    # assign arguments from tuple to variables
    relevant_file, reading_ghost, logger = tuple_arguments

    # read netCDF frame
    ncdf_root = Dataset(relevant_file)

    # set metadata variables to read
    metadata_vars_to_read = [
        "station_reference",
        "longitude",
        "latitude",
        "station_name",
        "measurement_altitude",
    ]
    metadata_read = []
    # iterate though metadata variables to read
    for meta_var in metadata_vars_to_read:
        # do extra work for non-GHOST data
        if not reading_ghost:
            # station reference
            if meta_var == "station_reference":
                if "station_reference" in ncdf_root.variables:
                    station_reference_var = "station_reference"
                elif "station_code" in ncdf_root.variables:
                    station_reference_var = "station_code"
                elif "station_name" in ncdf_root.variables:
                    station_reference_var = "station_name"
                else:
                    error = "Error: {} cannot be read because it has no station_name.".format(
                        relevant_file
                    )
                    logger.error(error)
                    sys.exit(1)

                meta_shape = ncdf_root[station_reference_var].shape
                meta_val = ncdf_root[station_reference_var][:]
                meta_val_dtype = np.array([meta_val[0]]).dtype
                if len(meta_shape) == 2:
                    if meta_val_dtype == np.dtype(object):
                        meta_val = np.array(["".join(val) for val in meta_val])
                    else:
                        meta_val = chartostring(meta_val)

                # get indices of all non-NaN stations (can be NaN for some non-GHOST files)
                non_nan_station_indices = np.array(
                    [
                        ref_ii
                        for ref_ii, ref in enumerate(meta_val)
                        if ref.lower() != "nan"
                    ]
                )

                # if have zero non-NaN station indices, then return from function without reading
                if len(non_nan_station_indices) == 0:
                    metadata_read = [np.array([]), np.array(
                        []), np.array([]), [], []]
                    ncdf_root.close()
                    return metadata_read

                # get station references for non-NaN stations
                meta_val = meta_val[non_nan_station_indices]

                # get first and last non_nan_station_indices
                fi = non_nan_station_indices[0]
                li = non_nan_station_indices[-1] + 1
                non_nan_station_indices_adjusted = non_nan_station_indices - fi

            # longitude
            elif meta_var == "longitude":
                if "longitude" in ncdf_root.variables:
                    meta_val = ncdf_root["longitude"][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]
                else:
                    meta_val = ncdf_root["lon"][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]

            # latitude
            elif meta_var == "latitude":
                if "latitude" in ncdf_root.variables:
                    meta_val = ncdf_root["latitude"][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]
                else:
                    meta_val = ncdf_root["lat"][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]

            # station name
            elif meta_var == "station_name":
                if "station_name" in ncdf_root.variables:
                    meta_shape = ncdf_root["station_name"].shape
                    meta_val = ncdf_root["station_name"][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]
                    meta_val_dtype = np.array([meta_val[0]]).dtype
                    if len(meta_shape) == 2:
                        if meta_val_dtype == np.dtype(object):
                            meta_val = np.array(["".join(val)
                                                for val in meta_val])
                        else:
                            meta_val = chartostring(meta_val)
                else:
                    meta_val = []

            # measurement altitude
            elif meta_var == "measurement_altitude":
                if meta_var in ncdf_root.variables:
                    meta_val = ncdf_root[meta_var][fi:li]
                    meta_val = meta_val[non_nan_station_indices_adjusted]
                else:
                    meta_val = []

        # GHOST metadata
        else:
            meta_val = ncdf_root[meta_var][:]

        # append read metadata
        metadata_read.append(meta_val)

    # close netCDF
    ncdf_root.close()

    # return read metadata
    return metadata_read


def check_forecast_dimension(tuple_arguments):
    """
    Determines the number of lead days of a NetCDF file, from its forecast dimension
    (interpolated files) or from its time axis (gridded forecast runs, which have no
    forecast dimension).

    Parameters
    ----------
    tuple_arguments : tuple
        The file path to the NetCDF file being inspected, the date in its filename
        ('YYYYMM', 'YYYYMMDD' or 'YYYYMMDDHH') for gridded files, None for interpolated files,
        and the resolution of the file (e.g. 'hourly'), the one gridded files are found under.

    Returns
    -------
    int
        The number of lead days, or 0 if the file has no forecast data.
    """

    # assign arguments from tuple to variables
    relevant_file, timestep, resolution = tuple_arguments

    # read netCDF frame, closed even if reading it fails
    with Dataset(relevant_file) as ncdf_root:
        # check if forecast day dimension exists
        if "forecast_day" in ncdf_root.dimensions:
            n_forecast_days = ncdf_root.dimensions["forecast_day"].size
        # gridded forecast runs (YYYYMMDDHH) have their lead days along the time axis
        elif (timestep is not None) and (len(timestep) == 10):
            # count complete lead days as the interpolation module does (number of timesteps
            # divided by timesteps per day, rounded down), so a gridded model and its interpolated
            # version agree. Runs shorter than a day, or in resolutions without forecasts
            # (e.g. monthly), are taken as 1 lead day
            n_timesteps = ncdf_root.dimensions["time"].size
            if resolution in TIMESTEPS_PER_DAY:
                n_forecast_days = max(1, n_timesteps // TIMESTEPS_PER_DAY[resolution])
            else:
                n_forecast_days = 1
        else:
            n_forecast_days = 0

    return n_forecast_days


def get_yearmonths_to_read(
    available_yearmonths, start_date_to_read, end_date_to_read, resolution
):
    """
    Determines which monthly data files fall within a specified date range based on temporal resolution.

    Parameters
    ----------
    available_yearmonths : list of str
        List of available file strings in 'YYYYMM' format.
    start_date_to_read : str or int
        The beginning of the requested period in 'YYYYMMDD' format.
    end_date_to_read : str or int
        The end of the requested period in 'YYYYMMDD' format.
    resolution : str
        The temporal resolution of the data (e.g., 'monthly', 'daily', or 'hourly').

    Returns
    -------
    list of str
        A subset of available_yearmonths representing the files required to cover the date range.
    """

    available_yearmonthdays = [
        int(yearmonth + "01") for yearmonth in available_yearmonths
    ]

    first_valid_file_ind = bisect.bisect_right(
        available_yearmonthdays, int(start_date_to_read)
    )
    if first_valid_file_ind != 0:
        first_valid_file_ind = first_valid_file_ind - 1
    last_valid_file_ind = bisect.bisect_left(
        available_yearmonthdays, int(end_date_to_read)
    )

    # read only complete months
    if resolution == "monthly":
        if str(end_date_to_read)[6:8] != "01":
            if str(end_date_to_read)[0:6] is str(available_yearmonths[-1]):
                last_valid_file_ind -= 1
        if str(start_date_to_read)[6:8] != "01":
            if str(start_date_to_read)[0:6] is str(available_yearmonths[0]):
                first_valid_file_ind += 1

    if first_valid_file_ind == last_valid_file_ind:
        return [available_yearmonths[first_valid_file_ind]]
    else:
        return available_yearmonths[first_valid_file_ind:last_valid_file_ind]


def get_default_qa(instance, speci):
    """
    Returns the standard GHOST quality assurance flags based on a species' physical limits.

    Parameters
    ----------
    instance : object
        An instance of the application class containing parameter metadata.
    speci : str
        The name of the chemical species or parameter to evaluate.

    Returns
    -------
    list
        A sorted list of integer codes representing the default QA flags.
    """

    if instance.parameter_dictionary[speci]["extreme_lower_limit"] < 0.0:
        return sorted(instance.default_qa_non_negative)
    else:
        return sorted(instance.default_qa_standard)


def get_frequency_code(resolution):
    """
    Maps human-readable temporal resolutions to Pandas offset aliases.

    Parameters
    ----------
    resolution : str
        The descriptive name of the temporal resolution (e.g., 'hourly', 'daily').

    Returns
    -------
    active_frequency_code : str
        The corresponding Pandas frequency string used for resampling and date ranges.
    """

    if resolution in ["hourly", "hourly_instantaneous"]:
        active_frequency_code = "h"
    elif resolution in ["3hourly", "3hourly_instantaneous"]:
        active_frequency_code = "3h"
    elif resolution in ["6hourly", "6hourly_instantaneous"]:
        active_frequency_code = "6h"
    elif resolution == "daily":
        active_frequency_code = "D"
    elif resolution == "monthly":
        active_frequency_code = "MS"
    elif resolution == "annual":
        active_frequency_code = "YS"

    return active_frequency_code


def get_chunk_size(active_resolution, chunk_resolution):
    """
    Calculates the number of data steps required to fill a specific temporal chunk.

    Parameters
    ----------
    active_resolution : str
        The base temporal resolution of the data (e.g., 'hourly', '3hourly').
    chunk_resolution : str
        The target resolution for data partitioning (e.g., 'daily').

    Returns
    -------
    int
        The ratio of the target duration to the base duration.
    """

    # convert resolutions to hours
    hours_dict = {
        "hourly": 1,
        "3hourly": 3,
        "6hourly": 6,
        "daily": 24,
    }

    base_hours = hours_dict[active_resolution]
    target_hours = hours_dict[chunk_resolution]

    return target_hours // base_hours


def check_for_ghost(network_name):
    """
    Determines if a given monitoring network comes from GHOST or not.

    Parameters
    ----------
    network_name : str
        The name of the atmospheric monitoring network to verify.

    Returns
    -------
    bool
        True if the network is a GHOST network, False otherwise.
    """

    if "/" in network_name:
        return False
    else:
        return True


def get_ghost_observational_tree(instance, ghost_version):
    """
    Creates a nested dictionary representing the GHOST observational data tree and exports it to JSON.

    Parameters
    ----------
    instance : object
        An instance of the application class containing GHOST configuration and versioning.
    ghost_version : str
        GHOST version of the data to scan, also used in the name of the exported JSON file.

    Returns
    -------
    dict
        A nested dictionary structure: {network: {resolution: {matrix: {species: [YYYYMM, ...]}}}}.
    """

    # create dictionary for storing filetree
    ghost_observation_data = {}

    # iterate through available networks
    for network in instance.ghost_available_networks:
        # check if directory for network exists
        # if not, continue
        if not os.path.exists(
            "%s/%s/%s" % (instance.ghost_root, network, ghost_version)
        ):
            continue

        # write empty dictionary for network
        ghost_observation_data[network] = {}

        # iterate through available resolutions
        for resolution in instance.ghost_available_resolutions:
            # check if directory for resolution exists
            # if not, continue
            if not os.path.exists(
                "%s/%s/%s/%s"
                % (instance.ghost_root, network, ghost_version, resolution)
            ):
                continue

            # write nested empty dictionary for resolution
            ghost_observation_data[network][resolution] = {}

            # get available species for network/resolution
            available_species = os.listdir(
                "%s/%s/%s/%s"
                % (instance.ghost_root, network, ghost_version, resolution)
            )

            # iterate through available files per species
            for speci in available_species:
                # get all available netCDF files
                available_files = os.listdir(
                    "%s/%s/%s/%s/%s"
                    % (
                        instance.ghost_root,
                        network,
                        ghost_version,
                        resolution,
                        speci,
                    )
                )

                # continue if have no files
                if len(available_files) == 0:
                    continue

                # get monthly start date (YYYYMM) of all files
                file_yearmonths = sorted(
                    [f.split("_")[-1][:6]
                     for f in available_files if f != "temporary"]
                )

                # get matrix for current species
                if speci in instance.parameter_dictionary:
                    matrix = instance.parameter_dictionary[speci]["matrix"]
                    if matrix not in ghost_observation_data[network][resolution]:
                        # write nested empty dictionary for matrix
                        ghost_observation_data[network][resolution][matrix] = {
                        }

                    # write nested dictionary for species, with associated file yearmonths
                    ghost_observation_data[network][resolution][matrix][
                        speci
                    ] = file_yearmonths

    # save file tree out to yaml
    write_json_file(
        join(
            PROVIDENTIA_ROOT,
            "settings/internal/ghost_filetree_{}.json".format(ghost_version),
        ),
        ghost_observation_data,
    )

    return ghost_observation_data


def get_nonghost_observational_tree(instance):
    """
    Creates a nested dictionary representing the non-GHOST observational data tree and exports it to JSON.

    Parameters
    ----------
    instance : object
        An instance of the application class containing non-GHOST configuration and directory roots.

    Returns
    -------
    dict
        A nested dictionary structure: {network: {resolution: {matrix: {species: [YYYYMM, ...]}}}}.
    """

    # create dictionary for storing filetree
    nonghost_observation_data = {}

    # iterate through networks
    for network in instance.available_observations["nonghost_networks"]:
        # check if directory for network exists
        # if not, continue
        if not os.path.exists("%s/%s" % (instance.nonghost_root, network)):
            continue

        # write empty dictionary for network
        nonghost_observation_data[network] = {}

        # iterate through available resolutions
        for resolution in instance.nonghost_available_resolutions:
            # check if directory for resolution exists
            # if not, continue
            if not os.path.exists(
                "%s/%s/%s" % (instance.nonghost_root, network, resolution)
            ):
                continue

            # write nested empty dictionary for resolution
            nonghost_observation_data[network][resolution] = {}

            # get available species for network/resolution
            available_species = os.listdir(
                "%s/%s/%s" % (instance.nonghost_root, network, resolution)
            )

            # iterate through available files per species
            for speci in available_species:
                # get all available netCDF files
                available_files = glob(
                    "%s/%s/%s/%s/%s_??????.nc"
                    % (instance.nonghost_root, network, resolution, speci, speci)
                )

                # continue if have no files
                if len(available_files) == 0:
                    continue

                # get monthly start date (YYYYMM) of all files
                file_yearmonths = sorted(
                    [f.split("_")[-1][:6] for f in available_files]
                )

                # get matrix for current species
                if speci in instance.parameter_dictionary:
                    matrix = instance.parameter_dictionary[speci]["matrix"]
                    if matrix not in nonghost_observation_data[network][resolution]:
                        # write nested empty dictionary for matrix
                        nonghost_observation_data[network][resolution][matrix] = {
                        }

                    # write nested dictionary for species, with associated file yearmonths
                    nonghost_observation_data[network][resolution][matrix][
                        speci
                    ] = file_yearmonths

    # save file tree out to yaml
    write_json_file(
        join(PROVIDENTIA_ROOT, "settings/internal/nonghost_filetree.json"),
        nonghost_observation_data,
    )

    return nonghost_observation_data


def get_networks_with_data(available_observation_data, resolution, matrices, species):
    """
    Get the networks with data for a resolution and at least one of the species, in one of
    the matrices, as the network menu of the dashboard shows them.

    Parameters
    ----------
    available_observation_data : dict
        Observational data in the date range, per network, resolution, matrix and species
        (see get_valid_obs_files_in_date_range).
    resolution : str
        Temporal resolution (e.g. hourly).
    matrices : list
        Matrices of the species (e.g. ["gas"]). No network has data without matrices.
    species : list
        Species (e.g. ["sconco3"]).

    Returns
    -------
    list
        Sorted names of the networks with data.
    """

    return sorted(
        network for network in available_observation_data.keys()
        if matrices
        and resolution in available_observation_data[network]
        and any(
            matrix in available_observation_data[network][resolution]
            and set(species) & set(available_observation_data[network][resolution][matrix])
            for matrix in matrices
        )
    )


def apply_ghost_version_fields(instance):
    """
    Set the fields of each species (units, formula, limits, minimum resolution, long name):
    those of the GHOST version when reading GHOST observations and the version has the species,
    so that they describe its data as stored, and those of the species reference otherwise
    (e.g. gridded or non-GHOST data). The matrix is always the reference's, as the menus and
    the observation data tree use it, and so is the GHOST key, which the standards of a version
    do not have as a field.

    Parameters
    ----------
    instance : object
        Instance with the parameter dictionary, the species reference, the standard parameters
        of the GHOST version and whether GHOST observations are read.
    """

    for speci, fields in instance.parameter_dictionary.items():
        source = instance.species_reference[speci]
        if instance.reading_ghost and (speci in instance.ghost_parameter_dictionary):
            source = instance.ghost_parameter_dictionary[speci]
        for field in fields:
            if field not in ["matrix", "ghost_key"]:
                fields[field] = source[field]


def get_default_bounds(instance, networkspeci):
    """
    Get the default lower and upper bounds of a species in the units of its data: the extreme
    limits of the species reference, converted from its standard units to the measurement units
    (which differ for non-GHOST data, kept in the units of their files). The bounds a user gives
    are not converted, as they are taken in the units of the data.

    Parameters
    ----------
    instance : object
        Instance with the parameter dictionary and, once data are read, the measurement units.
    networkspeci : str
        Network and species (e.g. EBAS|sconco3).

    Returns
    -------
    np.float32, np.float32
        Lower and upper bounds, NaN (no bound) when the units cannot be converted.
    """

    speci = networkspeci.split("|")[1]
    standard_parameter_speci = instance.parameter_dictionary[speci]
    lower_bound = np.float32(standard_parameter_speci["extreme_lower_limit"])
    upper_bound = np.float32(standard_parameter_speci["extreme_upper_limit"])

    # without data of the species (e.g. no network) there are no units to convert to
    measurement_units = getattr(instance, "measurement_units", {})
    if networkspeci not in measurement_units:
        return lower_bound, upper_bound

    initial_units = standard_parameter_speci["standard_units"]
    final_units = measurement_units[networkspeci]
    conversion_factor = get_conversion_factor(
        initial_units, final_units, standard_parameter_speci
    )
    if isinstance(conversion_factor, str) or np.isnan(conversion_factor):
        msg = (f"The default bounds of {networkspeci} cannot be converted from {initial_units} "
               f"to {final_units}, so no default bounds are applied.")
        show_message(instance, msg)
        return np.float32(np.nan), np.float32(np.nan)

    return np.float32(lower_bound * conversion_factor), np.float32(upper_bound * conversion_factor)


def get_minimum_resolution(instance, networkspeci):
    """
    Get the minimum resolution of a species (the smallest step between its reported values,
    one value per species in the species reference) in the units of its data: converted from
    its standard units to the measurement units (which differ for non-GHOST data, kept in the
    units of their files).

    Parameters
    ----------
    instance : object
        Instance with the parameter dictionary and, once data are read, the measurement units.
    networkspeci : str
        Network and species (e.g. EBAS|sconco3).

    Returns
    -------
    float or None
        Minimum resolution, None when it is not known or the units cannot be converted
        (the bounds of the species already say so at the read).
    """

    speci = networkspeci.split("|")[1]
    standard_parameter_speci = instance.parameter_dictionary[speci]
    minimum_resolution = standard_parameter_speci["minimum_resolution"]
    if pd.isnull(minimum_resolution):
        return None

    # without data of the species (e.g. no network) there are no units to convert to
    measurement_units = getattr(instance, "measurement_units", {})
    if networkspeci not in measurement_units:
        return minimum_resolution

    conversion_factor = get_conversion_factor(
        standard_parameter_speci["standard_units"], measurement_units[networkspeci],
        standard_parameter_speci
    )
    if isinstance(conversion_factor, str) or np.isnan(conversion_factor):
        return None

    return minimum_resolution * conversion_factor


def get_resolutions_with_data(available_observation_data, matrices, species):
    """
    Get the temporal resolutions with data for at least one of the species, in one of the
    matrices, in any network, as the resolution menu of the dashboard shows them.

    Parameters
    ----------
    available_observation_data : dict
        Observational data in the date range, per network, resolution, matrix and species
        (see get_valid_obs_files_in_date_range).
    matrices : list
        Matrices of the species (e.g. ["gas"]). There is no data without matrices.
    species : list
        Species (e.g. ["sconco3"]).

    Returns
    -------
    list
        Resolutions with data, from the finest to the coarsest (see get_temporal_resolution_order).
    """

    return sorted(
        {
            resolution
            for network in available_observation_data
            for resolution in available_observation_data[network]
            if matrices
            and any(
                matrix in available_observation_data[network][resolution]
                and set(species) & set(available_observation_data[network][resolution][matrix])
                for matrix in matrices
            )
        },
        key=get_temporal_resolution_order().__getitem__,
    )


def get_valid_obs_files_in_date_range(instance, start_date, end_date):
    """
    Filters the full observational data tree to identify files available within a specific date range.

    Parameters
    ----------
    instance : object
        An instance of the application class containing the full observational data tree.
    start_date : str
        The start date in 'YYYYMMDD' format.
    end_date : str
        The end date in 'YYYYMMDD' format.
    """

    # create dictionary to store available observational data
    instance.available_observation_data = {}

    # check if start/end date are valid values, if not, return with no valid obs. files
    # (the dashboard explains these cases in the tooltip of the read button instead of printing them)
    dashboard_active = instance.mode == "dashboard"
    if (not valid_date(start_date)) or (not valid_date(end_date)):
        msg = (
            f"One of start date ({start_date}) or end date ({end_date}) are not valid."
        )
        show_message(instance, msg, print=True, deactivate=dashboard_active)
        return

    # check end date is > start date, if not, return with no valid obs. files
    if int(start_date) >= int(end_date):
        msg = f"Start date ({start_date}) exceeds end date ({end_date})."
        show_message(instance, msg, print=True, deactivate=dashboard_active)
        return

    # check start date and end date are both within if valid date range (19000101 - 20500101),
    # if not, return with no valid obs. files
    if (
        (int(start_date) < 19000101)
        or (int(end_date) < 19000101)
        or (int(start_date) >= 20500101)
        or (int(end_date) >= 20500101)
    ):
        msg = (
            f"One of start date ({start_date}) or end date ({end_date}) are not valid."
        )
        show_message(instance, msg, print=True, deactivate=dashboard_active)
        return

    # get start date on first of month
    start_date_firstdayofmonth = int(str(start_date)[:6] + "01")

    # iterate through observational dictionary
    for network in instance.all_observation_data:
        for resolution in instance.all_observation_data[network]:
            for matrix in instance.all_observation_data[network][resolution]:
                for speci in instance.all_observation_data[network][resolution][matrix]:
                    # get available files
                    file_yearmonths = instance.all_observation_data[network][
                        resolution
                    ][matrix][speci]

                    # get file yearmonths within date range
                    valid_file_yearmonths = sorted(
                        [
                            ym
                            for ym in file_yearmonths
                            if (int("{}01".format(ym)) >= start_date_firstdayofmonth)
                            & (int("{}01".format(ym)) < int(end_date))
                        ]
                    )

                    # add yearmonths to available observation data dict
                    if len(valid_file_yearmonths) > 0:
                        if network not in instance.available_observation_data:
                            instance.available_observation_data[network] = {}
                        if (
                            resolution
                            not in instance.available_observation_data[network]
                        ):
                            instance.available_observation_data[network][
                                resolution
                            ] = {}
                        if (
                            matrix
                            not in instance.available_observation_data[network][
                                resolution
                            ]
                        ):
                            instance.available_observation_data[network][resolution][
                                matrix
                            ] = {}
                        instance.available_observation_data[network][resolution][
                            matrix
                        ][speci] = valid_file_yearmonths


def get_valid_interpolated_models(instance, start_date, end_date, resolution, networkspecies):
    """
    Get interpolated models in mod_root for current GHOST version

    Parameters
    ----------
    instance : object
        An instance of the application class containing directory roots and menu configurations.
    start_date : str
        The start date in 'YYYYMMDD' format.
    end_date : str
        The end date in 'YYYYMMDD' format.
    resolution : str
        The temporal resolution (e.g. 'hourly', 'daily').
    networkspecies : list of str
        The monitoring networks|species to match against model data.

    Returns
    -------
    dict
        Dictionary mapping each networkspeci (str, "network|speci") to a set of
        model names that have valid interpolated data available for it within
        the given date range and resolution.
    dict
        Nested dictionary of available interpolated model data, structured as
        {network: {resolution: {speci: {model: valid_file_yearmonths}}}}, where
        valid_file_yearmonths is a sorted list of 'YYYYMM' strings.
    dict
        Dictionary mapping (type, model, network, speci) tuples, with type
        fixed as "interpolated", to the file root path prefix (str) used to
        build the netCDF file paths for that model/network/speci combination.
    """

    # track which networkspecies each model has been interpolated for
    models = {
        networkspeci: set() for networkspeci in networkspecies
    }

    # create dictionary to store available model data
    available_model_data = {}
    file_roots = {}

    models_path = join(instance.mod_root, instance.ghost_version)
    if os.path.exists(models_path):
        available_models = os.listdir(
            "%s/%s" % (instance.mod_root, instance.ghost_version)
        )
    else:
        msg = (
            f"Cannot access interpolated model path, mod_root defined as {models_path} in data_paths.yaml."
        )
        show_message(instance, msg, print=True)
        return models, available_model_data, file_roots

    # get start date on first of month
    start_date_firstdayofmonth = int(str(start_date)[:6] + "01")

    # iterate through networks and species
    for networkspeci in networkspecies:
        network = networkspeci.split("|")[0]
        speci = networkspeci.split("|")[1]

        # iterate through available models
        for model in available_models:
            # get folder where interpolated models are saved
            if "/" not in network:
                files_directory = "%s/%s/%s/%s/%s/%s" % (
                    instance.mod_root,
                    instance.ghost_version,
                    model,
                    resolution,
                    speci,
                    network,
                )
            else:
                files_directory = "%s/%s/%s/%s/%s/%s" % (
                    instance.mod_root,
                    instance.ghost_version,
                    model,
                    resolution,
                    speci,
                    network.replace("/", "-"),
                )

            # test if interpolated directory exists for model
            # if it does not exit, continue
            if not os.path.exists(files_directory):
                continue
            else:
                # get all available netCDF files (handling potential permissions issues)
                try:
                    available_files = os.listdir(files_directory)
                except PermissionError:
                    continue

            # get monthly start date (YYYYMM) of all files
            file_yearmonths = sorted([f.split("_")[-1][:6]
                                     for f in available_files])

            # write nested dictionary for model, with associated file yearmonths
            if len(file_yearmonths) > 0:
                # get file yearmonths within date range
                valid_file_yearmonths = sorted(
                    [
                        ym
                        for ym in file_yearmonths
                        if (int("{}01".format(ym)) >= start_date_firstdayofmonth)
                        & (int("{}01".format(ym)) < int(end_date))
                    ]
                )

                # if have valid files, then add model to pop-up menu,
                # and add yearmonths to available model data
                if len(valid_file_yearmonths) > 0:
                    models[networkspeci].add(model)

                    if network not in available_model_data:
                        available_model_data[network] = {}
                    if resolution not in available_model_data[network]:
                        available_model_data[network][resolution] = {}
                    if speci not in available_model_data[network][resolution]:
                        available_model_data[network][resolution][speci] = {}
                    if (
                        model
                        not in available_model_data[network][resolution][speci]
                    ):
                        available_model_data[network][resolution][speci][
                            model
                        ] = valid_file_yearmonths

                    # store file root, so paths never have to be rebuilt when reading
                    file_roots[("interpolated", model, network, speci)] = "%s/%s_" % (
                        files_directory,
                        speci,
                    )

    return models, available_model_data, file_roots


def parse_model_filename(filename, speci):
    """
    Split a gridded model filename into speci, ensemble, date and statistic information (av, av_an).

    Parameters
    ----------
    filename : str
        Gridded model filename
    speci : str
        Speci

    Returns
    -------
    Returns
    -------
    dict or None
        None if the filename does not match the expected pattern. Otherwise a dictionary with:
        'speci' (str), 'ensemble' (three digit str, or None if the filename has none),
        'date' (str, 'YYYYMM', 'YYYYMMDD' or 'YYYYMMDDHH'), 'tags' (list of str after the date,
        e.g. ['av', 'an']), and 'prefix' / 'suffix' (str, text before and after the date,
        used to rebuild paths).
    """

    pattern = (r'^' + re.escape(speci) +
               r'(?:[-_](?P<ensemble>\d{3}))?'
               r'_(?P<date>\d{10}|\d{8}|\d{6})'
               r'(?P<extra>(?:_[a-zA-Z0-9]+)*)\.nc$')
    match = re.match(pattern, filename)
    if match is None:
        return None
    parsed = match.groupdict()

    return {'speci': speci,
            'ensemble': parsed['ensemble'],
            'date': parsed['date'],
            'tags': [t for t in parsed['extra'].split('_') if t],
            # prefix/suffix around the date, for rebuilding paths
            'prefix': filename[:match.start('date')],
            'suffix': parsed['extra']}


def model_file_overlaps_period(timestep, start, end, lead_days):
    """
    Check if a gridded model file can have data inside a period, based on the date
    in its filename (YYYYMM: monthly file, YYYYMMDD: daily file, YYYYMMDDHH: forecast run)

    Parameters
    ----------
    timestep : str
        Date in filename ('YYYYMM', 'YYYYMMDD' or 'YYYYMMDDHH')
    start : pd.Timestamp
        Start of period
    end : pd.Timestamp
        End of period (exclusive)
    lead_days : list of int
        Forecast lead days used from forecast runs

    Returns
    -------
    bool
        False if the file cannot have data inside the period
    """

    # YYYYMM
    if len(timestep) == 6:
        file_start = pd.to_datetime(timestep, format="%Y%m")
        file_end = file_start + pd.DateOffset(months=1)
    # YYYYMMDD
    elif len(timestep) == 8:
        file_start = pd.to_datetime(timestep, format="%Y%m%d")
        file_end = file_start + pd.Timedelta(days=1)
    # YYYYMMDDHH
    else:
        # forecast run start, taken from the file name
        run_start = pd.to_datetime(timestep, format="%Y%m%d%H")

        # get first time used in file considering lowest desired lead day
        file_start = run_start + pd.Timedelta(days=min(lead_days) - 1)

        # get last time used in file considering highest desired lead day
        file_end = run_start + pd.Timedelta(days=max(lead_days))

    return (file_start < end) and (file_end > start)


def get_forecast_run_mask(file_timestamps, run_start, lead_days):
    """
    Get mask of timesteps in a forecast run file used for the wanted lead days,
    where lead day N covers [run start + (N-1) days, run start + N days)

    Parameters
    ----------
    file_timestamps : np.array
        Timestamps of file (ns)
    run_start : pd.Timestamp
        Start of forecast run
    lead_days : list of int
        Wanted lead days (1 = first 24 hours after the model initialisation)

    Returns
    -------
    np.array
        Boolean mask, True for timesteps to use
    """

    # calculate time elapsed since model initialised for each timestep (ns)
    day = pd.Timedelta(days=1).value
    lead_offset = file_timestamps - run_start.value

    mask = np.zeros(file_timestamps.shape, dtype=bool)

    # add timesteps of each wanted lead day
    # lead time = 1: at least 0 h after run start, but less than 24 h
    # lead time = 2: at least 24 h after run start, but less than 48 h
    # lead time = 3: at least 48 h after run start, but less than 72 h
    # lead time = N: at least (N−1)×24 h after run start, but less than N×24 h
    for lead_day in lead_days:
        window_start = (lead_day - 1) * day
        mask |= (lead_offset >= window_start) & (
            lead_offset < window_start + day)

    return mask


def get_valid_gridded_models(instance, start_date, end_date, resolution, networkspecies):
    """
    Get gridded models in mod_to_interp_root

    Parameters
    ----------
    instance : object
        An instance of the application class containing directory roots and menu configurations.
    start_date : str
        The start date in 'YYYYMMDD' format.
    end_date : str
        The end date in 'YYYYMMDD' format.
    resolution : str
        The temporal resolution (e.g. 'hourly', 'daily').
    networkspecies : list of str
        The monitoring networks|species to match against model data.

    Returns
    -------
    dict
        Dictionary mapping each speci (str) to a set of model_id strings
        (formatted as "experiment-domain-ensemble") that have valid
        gridded data available for it within the given date range
        (and beyond for forecast files) and resolution.
    dict
        Nested dictionary of available gridded model data, structured
        as {domain: {resolution: {speci: {model_id: valid_file_timesteps}}}},
        where valid_file_timesteps is a sorted list of 'YYYYMM', 'YYYYMMDD' or
        'YYYYMMDDHH' strings.
    dict
        Dictionary mapping ("gridded", model_id, speci) tuples to the
        netCDF filename template (str) for that model/speci combination, with a
        '{date}' placeholder for the file timestep
        (e.g. '<dir>/od550du-006_{date}_an.nc').
    """

    # track which species each model has data for
    species = np.unique([networkspeci.split('|')[1]
                        for networkspeci in networkspecies])
    models = {
        speci: set() for speci in species
    }

    # create dictionary to store available model data
    available_model_data = {}
    file_roots = {}

    # get all different model names
    available_models = {}

    # on HPC, from interp_models, taking the paths of the model ids defined there
    if instance.machine != "local":
        for model_dict in interp_models.values():
            for model in model_dict["models"]:
                for models_path in model_dict["paths"]:
                    if os.path.exists(join(models_path, model)):
                        if model not in available_models:
                            available_models[model] = []
                        available_models[model].append(models_path)

    # from data_paths mod_to_interp_root
    models_path = instance.mod_to_interp_root
    if os.path.exists(models_path):
        for model in os.listdir(models_path):
            if model not in available_models:
                available_models[model] = []
            if models_path not in available_models[model]:
                available_models[model].append(models_path)

    if len(available_models) == 0:
        msg = (
            f"Cannot access gridded models, neither in the paths specified in {join('settings', 'interp_models.yaml')} "
            f"nor in mod_to_interp_root, defined as {models_path} in data_paths.yaml."
        )
        show_message(instance, msg, print=True)
        return models, available_model_data, file_roots

    # get start date on first of month
    start_date_firstdayofmonth = int(str(start_date)[:6] + "01")

    # iterate through species
    for speci in species:
        # iterate through available models
        for model, models_paths in available_models.items():
            for domain in instance.available_domains:
                # take first root where non interpolated directory exists for model
                files_directory = None
                for models_path in models_paths:
                    temp_files_directory = join(
                        models_path, model, domain, resolution, speci)
                    if os.path.exists(temp_files_directory):
                        files_directory = temp_files_directory
                        break

                # if it does not exist in any root, continue
                if files_directory is None:
                    continue

                # get all available netCDF files (handling potential permissions issues)
                try:
                    available_files = os.listdir(files_directory)
                except PermissionError:
                    continue

                # models can be formatted like:
                # - sconcno2_006_2022101900.nc
                # - sconco3_201604.nc
                # - od550du-006_2018082003_an.nc
                # - pm10_2017092100.nc
                # - sconco3-000_2019050900.nc
                # - od550du_2020061400_av_an.nc
                parsed_files = [parse_model_filename(
                    f, speci) for f in sorted(available_files)]
                parsed_files = [
                    parsed for parsed in parsed_files if parsed is not None]
                if len(parsed_files) == 0:
                    continue

                # group files per ensemble member, as a directory can hold more than one
                # (e.g. sconco3-000_2019050900.nc and sconco3-006_2019050900.nc)
                files_per_ensemble = {}
                for parsed in parsed_files:
                    # ensemble member, keeping any statistic tag so that, for example,
                    # od550du-006_2018082003.nc and od550du-006_2018082003_an.nc are kept apart
                    if parsed["ensemble"] is not None:
                        ensemble = "_".join(
                            [parsed["ensemble"]] + parsed["tags"])
                    # no ensemble member, so the statistic tags define the ensemble option
                    elif parsed["tags"]:
                        ensemble = "_".join(parsed["tags"])
                    else:
                        ensemble = "000"

                    files_per_ensemble.setdefault(ensemble, []).append(parsed)

                for ensemble, ensemble_files in files_per_ensemble.items():

                    # get timestep start date of all files
                    file_timesteps = sorted(
                        {parsed["date"] for parsed in ensemble_files})

                    # initialise valid timesteps
                    valid_file_timesteps = []

                    # write nested dictionary for model, with associated file timesteps
                    # monthly files (e.g. '202301')
                    if len(file_timesteps[0]) == 6:
                        valid_file_timesteps = sorted(
                            [
                                ym
                                for ym in file_timesteps
                                if (int("{}01".format(ym)) >= start_date_firstdayofmonth)
                                & (int("{}01".format(ym)) < int(end_date))
                            ]
                        )
                    # daily files (e.g. '2023010100')
                    elif len(file_timesteps[0]) > 6:
                        # keep files from previous month, as later lead days of forecast runs
                        # can fall inside period
                        prev_month_firstday = int(
                            (pd.Timestamp(str(start_date)[
                             :6] + "01") - pd.DateOffset(months=1)).strftime("%Y%m%d")
                        )
                        valid_file_timesteps = sorted(
                            [
                                ym
                                for ym in file_timesteps
                                if (int(ym[0:8]) >= prev_month_firstday)
                                & (int(ym[0:8]) < int(end_date))
                            ]
                        )
                        # do not show model if it only has files from previous month
                        if not any(int(ym[0:8]) >= start_date_firstdayofmonth for ym in valid_file_timesteps):
                            valid_file_timesteps = []

                    # if have valid files, then add model to pop-up menu,
                    # and add yearmonths to available model data
                    if len(valid_file_timesteps) > 0:
                        # model id shown on the models menu (experiment-domain-ensemble),
                        # used as key everywhere so both modes are looked up the same way
                        model_id = f"{model}-{domain}-{ensemble}"
                        models[speci].add(model_id)

                        if domain not in available_model_data:
                            available_model_data[domain] = {}
                        if resolution not in available_model_data[domain]:
                            available_model_data[domain][resolution] = {}
                        if speci not in available_model_data[domain][resolution]:
                            available_model_data[domain][resolution][speci] = {
                            }
                        if (
                            model_id
                            not in available_model_data[domain][resolution][speci]
                        ):
                            available_model_data[domain][resolution][speci][
                                model_id
                            ] = valid_file_timesteps

                        # store filename template, so paths never have to be rebuilt when
                        # reading (prefix/suffix carry the ensemble tag and trailing tags)
                        prefix = ensemble_files[0]["prefix"]
                        suffix = ensemble_files[0]["suffix"]
                        if len({(p["prefix"], p["suffix"]) for p in ensemble_files}) > 1:
                            msg = (
                                f"Model files in {files_directory} for ensemble {ensemble} do "
                                f"not all share the same name format, assuming "
                                f"{prefix}<date>{suffix}.nc"
                            )
                            show_message(instance, msg, print=True)
                        file_roots[
                            ("gridded", model_id, speci)
                        ] = "{}/{}{{date}}{}.nc".format(files_directory, prefix, suffix)

    return models, available_model_data, file_roots


def get_valid_models(instance, start_date, end_date, resolution, networkspecies):
    """
    Identifies models within a given date range and chosen networks and species.

    Parameters
    ----------
    instance : object
        An instance of the application class containing directory roots and menu configurations.
    start_date : str
        The start date in 'YYYYMMDD' format.
    end_date : str
        The end date in 'YYYYMMDD' format.
    resolution : str
        The temporal resolution (e.g. 'hourly', 'daily').
    networkspecies : list of str
        The monitoring networks|species to match against model data.
    """

    gridded_models, available_gridded_model_data, gridded_file_roots = get_valid_gridded_models(
        instance, start_date, end_date, resolution, networkspecies)
    interpolated_models, available_interpolated_model_data, interpolated_file_roots = get_valid_interpolated_models(
        instance, start_date, end_date, resolution, networkspecies)

    instance.available_model_data = {
        "interpolated": available_interpolated_model_data,
        "gridded": available_gridded_model_data,
    }

    instance.available_model_data_file_roots = {
        **interpolated_file_roots,
        **gridded_file_roots,
    }

    # set list of model names to add on models pop-up
    # models interpolated for at least one networkspeci
    if instance.mode not in ["report", "library"]:
        gridded_available_models = set.union(*gridded_models.values())
        interpolated_available_models = set.union(
            *interpolated_models.values())
        if networkspecies:
            models_to_add = sorted(
                set(gridded_available_models) | set(
                    interpolated_available_models)
            )
        else:
            models_to_add = []

        models_to_add = np.array(models_to_add)
        instance.models_menu["models"]["labels"] = models_to_add
        instance.models_menu["models"]["map_vars"] = models_to_add
        instance.models_menu["models"]["enabled"] = {
            "interpolated": {
                model_id: model_id in interpolated_available_models
                for model_id in models_to_add
            },
            "gridded": {
                model_id: model_id in gridded_available_models
                for model_id in models_to_add
            },
            "run": {
                model_id: model_id in gridded_available_models
                for model_id in models_to_add
            }
        }


def get_possible_temporal_resolutions():
    """
    Returns a comprehensive list of all supported temporal resolutions for data processing.

    Returns
    -------
    list
        A list of strings representing temporal resolutions from hourly to annual.
    """

    # define possible temporal resolutions
    possible_resolutions = [
        "hourly",
        "hourly_instantaneous",
        "3hourly",
        "3hourly_instantaneous",
        "6hourly",
        "6hourly_instantaneous",
        "daily",
        "monthly",
        "annual",
    ]

    return possible_resolutions


def get_temporal_resolution_order():
    """
    Provides a dictionary mapping temporal resolution names to their preferred display order in menus.

    Returns
    -------
    dict
        A dictionary where keys are resolution strings and values are integer ranks.
    """

    resolution_order_dict = {
        "hourly": 1,
        "3hourly": 2,
        "6hourly": 3,
        "hourly_instantaneous": 4,
        "3hourly_instantaneous": 5,
        "6hourly_instantaneous": 6,
        "daily": 7,
        "monthly": 8,
    }

    return resolution_order_dict


def get_possible_resampling_resolutions(resolution, daily_forecast=False):
    """
    Identifies permissible lower temporal resolutions for resampling based on the base resolution.

    Parameters
    ----------
    resolution : str
        The current temporal resolution of the data (e.g. 'hourly', 'daily').
    daily_forecast : bool, optional
        Flag indicating if the data belongs to a daily forecast cycle (default is False).

    Returns
    -------
    list of str
        A list of target resolutions that are coarser than or equal to the input resolution.
    """

    if daily_forecast:
        if resolution in ["hourly", "hourly_instantaneous"]:
            resolutions = ["hourly", "3hourly", "6hourly", "daily"]
        elif resolution in ["3hourly", "3hourly_instantaneous"]:
            resolutions = ["3hourly", "6hourly", "daily"]
        elif resolution in ["6hourly", "6hourly_instantaneous"]:
            resolutions = ["6hourly", "daily"]
        elif resolution == "daily":
            resolutions = ["daily"]
        elif resolution == "monthly":
            resolutions = []
        elif resolution == "annual":
            resolutions = []
    else:
        if resolution in ["hourly", "hourly_instantaneous"]:
            resolutions = ["hourly", "3hourly",
                           "6hourly", "daily", "monthly", "annual"]
        elif resolution in ["3hourly", "3hourly_instantaneous"]:
            resolutions = ["3hourly", "6hourly", "daily", "monthly", "annual"]
        elif resolution in ["6hourly", "6hourly_instantaneous"]:
            resolutions = ["6hourly", "daily", "monthly", "annual"]
        elif resolution == "daily":
            resolutions = ["daily", "monthly", "annual"]
        elif resolution == "monthly":
            resolutions = ["monthly", "annual"]
        elif resolution == "annual":
            resolutions = ["annual"]

    return resolutions


def get_periodic_relevant_temporal_resolutions(resolution):
    """
    Identifies the appropriate time cycles for periodic analysis based on a base temporal resolution.

    Parameters
    ----------
    resolution : str
        The name of the selected temporal resolution (e.g. 'hourly', 'daily').

    Returns
    -------
    relevant_temporal_resolutions : list
        A list of periodic groupings (e.g. 'hour', 'dayofweek') valid for the input resolution.
    """

    if "hourly" in resolution:
        relevant_temporal_resolutions = ["hour", "dayofweek", "month"]
    elif resolution == "daily":
        relevant_temporal_resolutions = ["dayofweek", "month"]
    elif resolution == "monthly":
        relevant_temporal_resolutions = ["month"]
    else:
        relevant_temporal_resolutions = []

    return relevant_temporal_resolutions


def get_periodic_nonrelevant_temporal_resolutions(resolution):
    """
    Identifies time cycles that cannot be analysed based on a base temporal resolution.

    Parameters
    ----------
    resolution : str
        The name of the selected temporal resolution (e.g. 'hourly', 'daily').

    Returns
    -------
    nonrelevant_temporal_resolutions : list
        A list of periodic groupings that are scientifically invalid for the input resolution.
    """

    if "hourly" in resolution:
        nonrelevant_temporal_resolutions = []
    elif resolution == "daily":
        nonrelevant_temporal_resolutions = ["hour"]
    elif resolution == "monthly":
        nonrelevant_temporal_resolutions = ["hour", "dayofweek"]
    else:
        nonrelevant_temporal_resolutions = ["hour", "dayofweek", "month"]

    return nonrelevant_temporal_resolutions


def valid_date(date_text):
    """
    Validates whether a given date string or integer conforms to the 'YYYYMMDD' format.

    Parameters
    ----------
    date_text : str or int
        The date value to be validated.

    Returns
    -------
    bool
        True if the date is valid and correctly formatted, False otherwise.
    """

    try:
        datetime.datetime.strptime(str(date_text), "%Y%m%d")
        return True
    except Exception:
        return False


def generate_file_trees(instance, ghost_version=None, only_ghost=False):
    """
    Handles the dynamic generation or loading of observational data catalogues.

    Parameters
    ----------
    instance : object
        An instance of the application class containing configuration flags and versioning.
    ghost_version : str, optional
        GHOST version of the filetree to generate or load. If None, instance.ghost_version is used.
        Only passed when updating the version from the dashboard dropdown.
    only_ghost : bool, optional
        If True, only the GHOST filetree is generated or loaded, and the previously loaded
        non-GHOST filetree is reused (default is False).
    """

    # get dictionaries of observational GHOST and non-GHOST filetrees, either created dynamically or loaded
    # if have filetree flags, then these overwrite any defaults
    gft = False
    if instance.generate_file_tree:
        gft = True
    elif instance.disable_file_tree:
        gft = False
    # by default generate filetree on MN5
    elif instance.machine in ["mn5", "nord4"]:
        gft = True
    # by default generate filetree locally
    elif instance.filetree_type == "local":
        gft = True

    # GHOST version is only passed to this function when updating version in dashboard from dropdown
    if ghost_version is None:
        ghost_version = instance.ghost_version

    # generate file trees
    ghost_filetree_path = join(
        PROVIDENTIA_ROOT,
        "settings/internal/ghost_filetree_{}.json".format(ghost_version),
    )

    # generate file trees for ghost
    if gft or (not os.path.exists(ghost_filetree_path)):
        instance.logger.info("")
        if not os.path.exists(ghost_filetree_path):
            instance.logger.info(
                f"Generating file tree {ghost_filetree_path}...")
        else:
            instance.logger.info(
                f"Updating file tree {ghost_filetree_path}...")
        instance.all_observation_data = get_ghost_observational_tree(
            instance, ghost_version)
    # load file trees
    else:
        instance.logger.info(f"Loading file tree {ghost_filetree_path}...")
        try:
            instance.all_observation_data = json.load(
                open(
                    join(
                        PROVIDENTIA_ROOT,
                        "settings/internal/ghost_filetree_{}.json".format(
                            ghost_version
                        ),
                    )
                )
            )
        except FileNotFoundError:
            error = "Error: Trying to load 'settings/internal/ghost_filetree_{}.json' but file does not exist. Run with the flag '--gft' to generate this file.".format(
                ghost_version
            )
            instance.logger.error(error)
            sys.exit(1)

    if instance.nonghost_root is not None and not only_ghost:
        nonghost_filetree_path = join(
            PROVIDENTIA_ROOT, "settings/internal/nonghost_filetree.json"
        )
        # generate file trees for nonghost
        if gft or (not os.path.exists(nonghost_filetree_path)):
            if not os.path.exists(nonghost_filetree_path):
                instance.logger.info(
                    f"Generating file tree {nonghost_filetree_path}..."
                )
            else:
                instance.logger.info(
                    f"Updating file tree {nonghost_filetree_path}...")
            instance.nonghost_observation_data = get_nonghost_observational_tree(
                instance)
        # load file trees
        else:
            instance.logger.info(
                f"Loading file tree {nonghost_filetree_path}...")
            try:
                instance.nonghost_observation_data = json.load(
                    open(
                        join(
                            PROVIDENTIA_ROOT, "settings/internal/nonghost_filetree.json"
                        )
                    )
                )
            except FileNotFoundError:
                error = "Error: Trying to load 'settings/internal/nonghost_filetree.json' but file does not exist. Run with the flag '--gft' to generate this file."
                instance.logger.error(error)
                sys.exit(1)

    # merge GHOST and non-GHOST filetrees
    # (when only updating the GHOST version, reuse the previously loaded non-GHOST filetree)
    if instance.nonghost_root is not None and hasattr(instance, "nonghost_observation_data"):
        instance.all_observation_data = {
            **instance.all_observation_data,
            **instance.nonghost_observation_data,
        }


def get_valid_metadata(read_instance, variable, valid_station_idxs, networkspeci):
    """
    Extracts the first non-NaN metadata values for selected stations across all time steps.

    Parameters
    ----------
    read_instance : object
        An instance of the application class responsible for data reading operations.
    variable : str
        The specific metadata field to retrieve (e.g., 'station_name', 'latitude').
    valid_station_idxs : list of int
        Indices of the stations to be processed.
    networkspeci : str
        A combined string representing the network and species identifier.

    Returns
    -------
    valid_metadata : list
        A list of non-null metadata values, one per station.
    """

    stations_metadata = read_instance.canvas_instance.selected_station_metadata[
        networkspeci
    ][variable][valid_station_idxs, :]
    valid_metadata = []
    for station_metadata in stations_metadata:
        first_valid_station_metadata = next(
            (value for value in station_metadata if value == value), "nan"
        )
        # if metadata returns an array, get first
        if isinstance(first_valid_station_metadata, (np.ndarray)):
            first_valid_station_metadata = first_valid_station_metadata.item()
        valid_metadata.append(first_valid_station_metadata)

    return valid_metadata


def _is_leap_year(year):
    """
    Determine whether a given year is a leap year under the standard Gregorian rule.

    This helper is used when constructing monthly timestamps for calendars that
    require explicit month-length handling.

    Parameters
    ----------
    year : int
        Calendar year to test.

    Returns
    -------
    bool
        True if the year is a leap year under the standard Gregorian rule,
        otherwise False.
    """
    return (year % 4 == 0) and ((year % 100 != 0) or (year % 400 == 0))


def _days_in_month(year, month, calendar):
    """
    Return the number of days in a month for a specified calendar.

    The helper supports both standard/Gregorian-like calendars and non-standard
    netCDF calendars such as ``360_day``, ``365_day`` / ``noleap``, and
    ``366_day`` / ``all_leap``. It is primarily used when constructing dates
    from ``months since ...`` offsets.

    Parameters
    ----------
    year : int
        Calendar year of the target month.
    month : int
        Month number in the range 1-12.
    calendar : str
        NetCDF calendar name. Examples include ``'standard'``, ``'gregorian'``,
        ``'proleptic_gregorian'``, ``'360_day'``, ``'365_day'``, ``'noleap'``,
        ``'366_day'``, or ``'all_leap'``.

    Returns
    -------
    int
        Number of days in the requested month under the specified calendar.
    """
    if calendar == "360_day":
        return 30

    if month in (1, 3, 5, 7, 8, 10, 12):
        return 31
    if month in (4, 6, 9, 11):
        return 30

    # February
    if calendar in ("all_leap", "366_day"):
        return 29
    if calendar in ("noleap", "365_day"):
        return 28

    return 29 if _is_leap_year(year) else 28


def _parse_origin_parts(origin_str):
    """
    Parse a netCDF time-origin string into its date and time components.

    Parsing is delegated to ``pandas.Timestamp`` so that common ISO-like and
    netCDF-style origin strings are handled consistently.

    Parameters
    ----------
    origin_str : str
        Origin timestamp string extracted from a netCDF ``units`` attribute,
        for example ``'2018-12-01'`` or ``'2018-12-01 00:00:00'``.

    Returns
    -------
    year : int
        Parsed year component.
    month : int
        Parsed month component.
    day : int
        Parsed day component.
    hour : int
        Parsed hour component.
    minute : int
        Parsed minute component.
    second : int
        Parsed second component.
    microsecond : int
        Parsed microsecond component.
    """
    ts = pd.Timestamp(origin_str)
    return ts.year, ts.month, ts.day, ts.hour, ts.minute, ts.second, ts.microsecond


def _add_months_to_ym(year, month, delta_months):
    """
    Add an integer number of months to a ``(year, month)`` pair.

    This helper is used when converting ``months since ...`` time coordinates
    into concrete calendar dates.

    Parameters
    ----------
    year : int
        Starting year.
    month : int
        Starting month in the range 1-12.
    delta_months : int
        Integer number of months to add. May be positive, zero, or negative.

    Returns
    -------
    new_year : int
        Year after the month offset has been applied.
    new_month : int
        Month after the month offset has been applied, in the range 1-12.
    """
    total = year * 12 + (month - 1) + int(delta_months)
    new_year = total // 12
    new_month = (total % 12) + 1
    return new_year, new_month


def _num2date_months(values, origin_str, calendar):
    """
    Convert ``months since ...`` offsets into calendar-aware datetime objects.

    This helper explicitly handles monthly data, including non-standard netCDF
    calendars. The function assumes that the monthly offsets are integer-valued,
    which is the normal case for monthly data files. If the day-of-month in the
    origin timestamp is not valid in a target month, it is clamped to the last
    valid day of that month for the chosen calendar.

    Parameters
    ----------
    values : numpy.ndarray
        Numeric month offsets read from the netCDF ``time`` variable. These are
        expected to be integer month counts.
    origin_str : str
        Origin timestamp string extracted from the netCDF ``units`` attribute.
    calendar : str
        NetCDF calendar name associated with the time variable.

    Returns
    -------
    dates : list
        List of calendar-aware datetime objects, typically instances of the
        appropriate ``cftime`` datetime class for the requested calendar.
    """
    values = np.asarray(values, dtype=np.float64)

    if not np.allclose(values, np.round(values), equal_nan=False):
        raise ValueError(
            f"Monthly time coordinate contains non-integer month offsets: {values}"
        )

    offsets = np.round(values).astype(int)

    year, month, day, hour, minute, second, microsecond = _parse_origin_parts(
        origin_str
    )
    cls = _CFTIME_CLASS.get(calendar, cftime.DatetimeGregorian)

    out = []
    for delta_months in offsets:
        yy, mm = _add_months_to_ym(year, month, delta_months)
        dd = min(day, _days_in_month(yy, mm, calendar))
        out.append(cls(yy, mm, dd, hour, minute, second, microsecond))

    return out


def _seconds_to_asi8(seconds):
    """
    Convert integer Unix seconds to int64 nanosecond timestamps.

    This helper is used to preserve the historical Providentia behavior of
    working at whole-second resolution while still returning timestamps in the
    same integer-nanosecond format as ``DatetimeIndex.asi8``.

    Parameters
    ----------
    seconds : array-like
        Integer or float-like Unix seconds since 1970-01-01 00:00:00. Values
        are converted to int64 seconds before scaling to nanoseconds.

    Returns
    -------
    timestamps : numpy.ndarray
        One-dimensional array of int64 nanosecond timestamps.
    """
    seconds = np.asarray(seconds, dtype=np.int64)
    return seconds * 1_000_000_000


def _dates_to_asi8_seconds(dates, calendar):
    """
    Convert datetime-like objects to int64 nanosecond timestamps at second resolution.

    This helper intentionally discards sub-second precision. That behavior is
    designed to match the historical Providentia logic, which explicitly removed
    microseconds or cast decoded dates to ``datetime64[s]`` before obtaining
    integer timestamps. This avoids problems caused by tiny floating-point artefacts
    in decoded time coordinates.

    Parameters
    ----------
    dates : sequence
        Sequence of datetime-like objects. This may contain standard Python
        ``datetime`` objects, NumPy datetime-like objects, pandas-compatible
        datetime values, or ``cftime`` datetime instances.
    calendar : str
        NetCDF calendar name used to interpret ``cftime`` dates correctly.

    Returns
    -------
    timestamps : numpy.ndarray
        One-dimensional array of int64 nanosecond timestamps corresponding to
        whole-second times only. Any sub-second precision in the input is
        intentionally discarded.
    """
    dates = np.asarray(dates, dtype=object)

    if dates.size == 0:
        return np.array([], dtype=np.int64)

    first = dates.flat[0]

    # ------------------------------------------------------
    # cftime path (works for DatetimeGregorian too)
    # ------------------------------------------------------
    if isinstance(first, cftime.datetime):
        seconds = cftime.date2num(
            dates.tolist(), units="seconds since 1970-01-01 00:00:00", calendar=calendar
        )
        seconds = np.floor(np.asarray(
            seconds, dtype=np.float64)).astype(np.int64)
        return _seconds_to_asi8(seconds)

    # ------------------------------------------------------
    # Standard datetime-like path
    # ------------------------------------------------------
    dt64_s = pd.to_datetime(dates).to_numpy(dtype="datetime64[s]")
    seconds = dt64_s.astype(np.int64)
    return _seconds_to_asi8(seconds)


def time_var_to_asi8(time_var):
    """
    Convert a netCDF ``time`` variable to integer nanosecond timestamps.

    The function supports the common resolutions used in Providentia:
    hourly, 3-hourly, 6-hourly, daily, and monthly. It also respects the
    ``calendar`` attribute on the netCDF time variable.

    A fast vectorized conversion path is used for standard/Gregorian-like
    calendars when the units are expressed in seconds, minutes, hours, or
    days since a standard origin timestamp. Monthly data and non-standard
    calendars automatically fall back to a safer calendar-aware conversion path.

    IMPORTANT:
    ----------
    This function intentionally normalizes all timestamps to whole-second
    precision. That mirrors the historical Providentia behavior and avoids
    issues caused by tiny floating-point artefacts in decoded netCDF times.

    Parameters
    ----------
    time_var : netCDF4.Variable
        NetCDF time variable. The variable must contain numeric offsets and a
        ``units`` attribute of the form ``'<unit> since <origin>'``. If present,
        the ``calendar`` attribute is also used to ensure correct interpretation
        of the time axis.

    Returns
    -------
    file_timestamp : numpy.ndarray
        One-dimensional array of int64 nanosecond timestamps in Unix-epoch
        nanoseconds (``asi8`` style), suitable for comparison against
        pandas/NumPy ``datetime64[ns]``-based integer time axes.
    """
    units = time_var.units.strip()
    calendar = getattr(time_var, "calendar", "standard")
    values = np.asarray(time_var[:], dtype=np.float64)

    unit_part, origin_part = units.split("since", 1)
    unit = unit_part.strip().lower()
    origin_str = origin_part.strip()

    # ------------------------------------------------------
    # FAST PATH for standard/Gregorian-like calendars
    # and second/minute/hour/day units
    #
    # We intentionally normalize to whole seconds.
    # ------------------------------------------------------
    standard_cals = {"standard", "gregorian", "proleptic_gregorian"}

    sec_per_unit = {
        "second": 1,
        "seconds": 1,
        "sec": 1,
        "secs": 1,
        "minute": 60,
        "minutes": 60,
        "min": 60,
        "mins": 60,
        "hour": 3600,
        "hours": 3600,
        "hr": 3600,
        "hrs": 3600,
        "day": 86400,
        "days": 86400,
    }

    if calendar in standard_cals and unit in sec_per_unit:
        try:
            origin_s = np.datetime64(origin_str.replace(
                " ", "T"), "s").astype(np.int64)
            delta_s = np.floor(values * sec_per_unit[unit]).astype(np.int64)
            return _seconds_to_asi8(origin_s + delta_s)
        except Exception:
            # Fall through to safe path if the fast path fails to parse
            pass

    # ------------------------------------------------------
    # MONTHLY path
    # ------------------------------------------------------
    if unit in ("month", "months"):
        dates = _num2date_months(values, origin_str, calendar)
        return _dates_to_asi8_seconds(dates, calendar)

    # ------------------------------------------------------
    # SAFE GENERAL PATH for everything else
    # ------------------------------------------------------
    dates = num2date(values, units=units, calendar=calendar)
    return _dates_to_asi8_seconds(dates, calendar)


def get_model_id(data_label_raw):
    """
    Get model id of a raw data label, without forecast suffix or interpolation mode
    (e.g. 'fc::gridded' and 'fc-day3::interpolated' both give 'fc')
    """
    return re.sub(
        r"(-(daily|combined|day)\d*)?(::(interpolated|gridded))?$", "", data_label_raw
    )


def add_forecast_suffix(data_label, forecast_suffix):
    """
    Add forecast suffix to a data label, before its interpolation mode tag
    (e.g. 'fc::gridded' and 'day3' give 'fc-day3::gridded', 'fc (gridded)' gives
    'fc-day3 (gridded)', 'fc' gives 'fc-day3'), the order the model field is read in
    """
    for mode_tag in ["::interpolated", "::gridded", " (gridded)"]:
        if data_label.endswith(mode_tag):
            return "{}-{}{}".format(data_label[: -len(mode_tag)], forecast_suffix, mode_tag)
    return "{}-{}".format(data_label, forecast_suffix)


def remove_forecast_suffix(data_label):
    """
    Remove forecast suffix from a data label, keeping its interpolation mode tag
    (e.g. 'fc-day3::gridded' gives 'fc::gridded', 'fc-daily (gridded)' gives 'fc (gridded)')
    """
    return re.sub(
        r"-(daily|combined|day)\d*(?=(::interpolated|::gridded| \(gridded\))?$)", "", data_label
    )


def replace_forecast_suffix(data_label, forecast_suffix):
    """
    Replace forecast suffix of a data label, keeping its interpolation mode tag
    (e.g. 'fc-daily3::interpolated' and 'daily' give 'fc-daily::interpolated')
    """
    return add_forecast_suffix(remove_forecast_suffix(data_label), forecast_suffix)


def get_gridded_model_base_data_labels(read_instance):
    """
    Get base labels whose forecast days the gridded model loaded is read for, without
    the forecast suffix (e.g. 'fc-day3', 'fc-daily1' and 'fc-daily' all give 'fc'):
    its interpolated versions, or the gridded model itself when it is not loaded
    interpolated (e.g. 'fc-day3 (gridded)' gives 'fc (gridded)'), empty if no gridded
    model is loaded
    """

    # take the first gridded model, as it is the only one read
    gridded_model_ids = [
        get_model_id(data_label_raw)
        for data_label_raw in read_instance.data_labels_raw
        if data_label_raw.endswith("::gridded")
    ]
    if len(gridded_model_ids) == 0:
        return set()

    # match models on the raw label, as the display label can be an alias,
    # but return the display label, as forecast indices are stored per display label
    base_data_labels = {
        remove_forecast_suffix(data_label)
        for data_label, data_label_raw in zip(
            read_instance.data_labels, read_instance.data_labels_raw
        )
        if (not data_label_raw.endswith("::gridded"))
        and (get_model_id(data_label_raw) == gridded_model_ids[0])
    }

    # gridded model not loaded interpolated is split into its own forecast labels
    if not base_data_labels:
        base_data_labels = {
            remove_forecast_suffix(data_label)
            for data_label, data_label_raw in zip(
                read_instance.data_labels, read_instance.data_labels_raw
            )
            if data_label_raw.endswith("::gridded")
            and (get_model_id(data_label_raw) == gridded_model_ids[0])
        }

    return base_data_labels


def get_map_lead_days(read_instance):
    """
    Get forecast lead days loaded, so gridded model uses the same forecast days
    as its interpolated versions (day 1 if it is not loaded interpolated
    or no forecast option is loaded)
    """

    # use the forecast days selected for the interpolated versions of the gridded
    # model (all if none selected), taken from the forecast indices set when reading,
    # never the ones of other models
    base_data_labels = get_gridded_model_base_data_labels(read_instance)
    lead_days = set()
    for forecast_indices in read_instance.forecast_indices_per_data_label.values():
        for base_data_label, indices in forecast_indices.items():
            if base_data_label in base_data_labels:
                lead_days.update(index + 1 for index in indices.values())

    return sorted(lead_days) if lead_days else [1]


def is_gridded_model_forecast(read_instance):
    """
    Check if the gridded model loaded is a forecast experiment: any of its available
    files for the loaded species is a forecast run (timestep with hour, e.g. '2023010100'),
    as read_gridded_data decides. Known from the file tree, so it can be used before
    the gridded data is read
    """

    # take the first gridded model, as it is the only one read
    gridded_model_ids = [
        get_model_id(data_label_raw)
        for data_label_raw in read_instance.data_labels_raw
        if data_label_raw.endswith("::gridded")
    ]
    if len(gridded_model_ids) == 0:
        return False
    model_id = gridded_model_ids[0]
    domain = model_id.rsplit("-", 2)[1]

    species = {networkspeci.split("|")[1] for networkspeci in read_instance.networkspecies}
    available_species = (
        read_instance.available_model_data.get("gridded", {})
        .get(domain, {})
        .get(read_instance.resolution, {})
    )

    return any(
        len(timestep) == 10
        for speci in species
        for timestep in available_species.get(speci, {}).get(model_id, [])
    )


def get_data_label_lead_day(read_instance, data_label):
    """
    Get forecast lead day of a data label of the gridded model in day forecast mode
    (e.g. 'fc-day3' gives 3), or None if the data label is not a single forecast day
    (e.g. 'fc', 'fc-daily' or 'fc-combined', which merge all loaded lead days)
    or belongs to another model
    """

    if not data_label:
        return None

    # only labels of the interpolated versions of the gridded model, so the grid
    # never takes the lead day of another model
    base_data_labels = get_gridded_model_base_data_labels(read_instance)

    # look the label up in the forecast indices set when reading, rather than parsing
    # its suffix, as an alias could end in '-dayN' without being a forecast day
    for forecast_indices in read_instance.forecast_indices_per_data_label.values():
        for base_data_label, indices in forecast_indices.items():
            if (base_data_label in base_data_labels) and (data_label in indices):
                return indices[data_label] + 1

    return None


def get_map_grid_forecast_lead_days(read_instance, data_label):
    """
    Get the lead days of map_grid_forecast_lead_days that were loaded, to average on the grid
    drawn under the map of a data label, or None to keep the default (the lead day of
    the data label in day forecast mode, otherwise all loaded lead days)

    Parameters
    ----------
    read_instance : object
        Instance with the configuration and forecast indices (dashboard, report or library)
    data_label : str
        Data label of the map

    Returns
    -------
    list of int or None
        Lead days to average on the grid, None to keep the default
    """

    if not read_instance.map_grid_forecast_lead_days:
        return None

    # gridded models that are not forecast experiments have no lead days to choose
    # (warned about after reading)
    if not is_gridded_model_forecast(read_instance):
        return None

    # maps of a single forecast day (e.g. 'fc-day3') keep their own lead day
    if get_data_label_lead_day(read_instance, data_label) is not None:
        return None

    # only lead days loaded (the ones not loaded are warned about after reading)
    loaded_lead_days = get_map_lead_days(read_instance)
    lead_days = [
        lead_day for lead_day in read_instance.map_grid_forecast_lead_days
        if lead_day in loaded_lead_days
    ]

    return lead_days if lead_days else None


def is_on_map_grid(read_instance, data_label, map_grid_lead_days):
    """
    Check if the lead day of a data label is drawn on the map grid. Labels that are
    not a single forecast day (e.g. 'fc-daily') are, unless no lead day is drawn

    Parameters
    ----------
    read_instance : object
        Instance with the forecast indices set when reading (dashboard, report or library)
    data_label : str
        Data label to check
    map_grid_lead_days : list of int or None
        Lead days drawn on the map grid, None if all loaded lead days are drawn

    Returns
    -------
    bool
        True if the data label is drawn on the map grid
    """

    if map_grid_lead_days is None:
        return True
    lead_day = get_data_label_lead_day(read_instance, data_label)
    if lead_day is None:
        return len(map_grid_lead_days) > 0

    return lead_day in map_grid_lead_days


def get_grid_title(read_instance, data_label, lead_days=None):
    """
    Get the text added to the title of a map to describe the grid drawn under it
    (e.g. 'fc (gridded, mean of lead days 2 and 4)'), with the same lead days
    get_gridded_statistic uses: the lead days given, or if none are given the lead day
    of the data label in day forecast mode, otherwise all loaded lead days. Gridded models
    that are not forecast experiments are described without lead days (e.g. 'fc (gridded)')
    """

    # the gridded model is named in every map, as the grid may belong to another model
    # (first gridded model is the one read). The ' (gridded)' suffix is moved into
    # the brackets (an alias has none)
    gridded_label = next(
        label
        for label, label_raw in zip(read_instance.data_labels, read_instance.data_labels_raw)
        if label_raw.endswith("::gridded")
    )
    gridded_label = remove_forecast_suffix(gridded_label).replace(" (gridded)", "")

    # gridded models that are not forecast experiments have no lead days
    if not is_gridded_model_forecast(read_instance):
        return f"{gridded_label} (gridded)"

    if lead_days is None:
        lead_day = get_data_label_lead_day(read_instance, data_label)
        if lead_day is not None:
            lead_days = [lead_day]
        else:
            lead_days = get_map_lead_days(read_instance)

    lead_days = [str(day) for day in lead_days]
    if len(lead_days) > 1:
        str_lead_days = "mean of lead days {} and {}".format(", ".join(lead_days[:-1]), lead_days[-1])
    else:
        str_lead_days = f"lead day {lead_days[0]}"

    return f"{gridded_label} (gridded, {str_lead_days})"
