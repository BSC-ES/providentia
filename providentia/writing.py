""" Functions for writing numpy, netCDF and configuration files """

import copy
import os

from netCDF4 import Dataset
import numpy as np
import pandas as pd
import xarray as xr
import yaml

from providentia.auxiliar import CURRENT_PATH, join
from .configuration import write_conf
from .auxiliar import join_unique
from .read_aux import get_default_bounds, get_default_qa
from .statistics import do_resampling, merge_forecast_days

# get current path and providentia root path
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])


def export_data_npz(prv, fname, input_dialogue=False, set_in_memory=False):
    """
    Exports current data, GHOST data, and metadata from memory to a compressed NumPy format.

    Parameters
    ----------
    prv : object
        Instance of the application (Dashboard or Library) containing data and settings.
    fname : str
        The filename or path for the saved .npz file.
    input_dialogue : bool, optional
        Whether to prompt the user to choose between filtered or raw data export.
    set_in_memory : bool, optional
        If True, loads the saved data back into memory and deletes the physical file.

    Returns
    -------
    data : NpzFile or bool
        Returns the loaded NpzFile if set_in_memory is True, False if a dialogue is cancelled,
        otherwise True on successful export.
    """

    # import the input dialog of the dashboard
    from .dashboard.components.input_dialog import InputDialog

    # ensure fname has correct extension
    if fname[-4:] != ".npz":
        fname = "{}.npz".format(fname)

    # open dialog to choose if data is filtered or not
    if input_dialogue:
        title = "Export data"
        msg = "Select option"
        options = [
            "Apply metadata filters, data filters, temporal colocation, calibration factor, and resampling to exported data",
            "Do not apply metadata filters, data filters, temporal colocation, calibration factor, and resampling to exported data",
        ]
        dialog = InputDialog(prv, title, msg, options)
        selected_option, okpressed = dialog.selected_option, dialog.okpressed
        if okpressed is False:
            return False
        if selected_option == options[0]:
            apply_filters = True
        elif selected_option == options[1]:
            apply_filters = False
    else:
        apply_filters = True

    # create dict to save data
    save_data_dict = {}

    # save data / ghost data / metadata
    for networkspeci in prv.networkspecies:
        # get species
        speci = networkspeci.split("|")[1]

        # get data array
        # if apply_filters is active get the filtered data array
        # also temporally resample data if required
        if apply_filters:
            # get valid station indices
            valid_station_inds = prv.valid_station_inds_temporal_colocation[
                networkspeci
            ][prv.observations_data_label]

            # get filtered data array, cut immediately for valid station inds
            # (subsetting first avoids allocating a full-size copy of the whole
            # networkspeci array: np.take() already returns an independent
            # array, and the temporal colocation NaN mask below only needs to
            # be computed over the selected stations, not the whole array)
            data_array = np.take(
                prv.data_in_memory_filtered[networkspeci], valid_station_inds, axis=1
            )

            # apply NaNs for temporal colocation
            data_array[
                :, prv.temporal_colocation_nans[networkspeci][valid_station_inds]
            ] = np.nan

            # do resampling (if set)
            if prv.resampling_resolution != "None":
                data_array, time_array_resampled = do_resampling(
                    prv, data_array, update=False
                )

            # set time array
            time_array = prv.time_index_after_filter

        # otherwise, take unfiltered array
        else:
            # get valid station indices (all)
            valid_station_inds = np.arange(
                prv.data_in_memory[networkspeci].shape[1], dtype=np.int32
            )

            # get unfiltered data array
            # (.copy() suffices: pure float32 data; kept independent from prv.data_in_memory
            # since this array is handed back to the caller / written out)
            data_array = prv.data_in_memory[networkspeci].copy()

            # if daily or combined forecast need to merge forecast days separated as different models in 1 tiled dimension
            if (prv.daily_forecast) or (prv.combined_forecast):
                # merge forecast days as different models to same dimension (tiled)
                unique_base_data_labels = [
                    label.split("-daily")[0].split("-combined")[0]
                    for label in prv.data_labels
                ]
                data_array = merge_forecast_days(
                    prv,
                    networkspeci,
                    prv.original_data_labels,
                    unique_base_data_labels,
                    data_array,
                )

            # set time array
            time_array = prv.time_index_after_filter

        # save data / metadata
        save_data_dict["{}_data".format(networkspeci)] = data_array
        save_data_dict["{}_metadata".format(networkspeci)] = np.take(
            prv.metadata_in_memory_filtered[networkspeci], valid_station_inds, axis=0
        )
        # save GHOST specific variables
        if prv.reading_ghost:
            save_data_dict["{}_ghost_data".format(networkspeci)] = np.take(
                prv.ghost_data_in_memory[networkspeci], valid_station_inds, axis=1
            )
            save_data_dict["{}_qa".format(networkspeci)] = np.unique(
                prv.qa_per_species[speci]
            )
            save_data_dict["{}_flags".format(networkspeci)] = np.unique(prv.flags)

    # save out key variables
    save_data_dict["time"] = time_array
    save_data_dict["resolution"] = prv.resolution
    save_data_dict["data_labels"] = prv.data_labels
    save_data_dict["start_date"] = prv.start_date
    save_data_dict["end_date"] = prv.end_date
    save_data_dict["temporal_colocation"] = prv.temporal_colocation
    save_data_dict["spatial_colocation"] = prv.spatial_colocation
    save_data_dict["filter_species"] = prv.filter_species
    save_data_dict["forecast"] = prv.forecast
    if prv.reading_ghost:
        save_data_dict["ghost_version"] = prv.ghost_version
        save_data_dict["ghost_data_variables"] = prv.ghost_data_vars_to_read

    # save resampled time and resolution
    if (prv.resampling_resolution != "None") & (apply_filters):
        save_data_dict["time_resampled"] = time_array_resampled
        save_data_dict["resampling_resolution"] = prv.resampling_resolution

    # save out statistical information
    save_data_dict["statistic_mode"] = prv.statistic_mode
    save_data_dict["statistic_aggregation"] = prv.statistic_aggregation
    save_data_dict["periodic_statistic_mode"] = prv.periodic_statistic_mode
    save_data_dict[
        "periodic_statistic_aggregation"
    ] = prv.periodic_statistic_aggregation
    save_data_dict[
        "timeseries_statistic_aggregation"
    ] = prv.timeseries_statistic_aggregation

    # save out miscellaneous variables
    calibration_factor = ""
    for factor_ii, (mod, factor) in enumerate(prv.calibration_factor.items()):
        if factor_ii == (len(prv.calibration_factor) - 1):
            calibration_factor += "{} ({})".format(mod, factor)
        else:
            calibration_factor += "{} ({}), ".format(mod, factor)
    save_data_dict["calibration_factor"] = calibration_factor
    save_data_dict["remove_extreme_stations"] = prv.remove_extreme_stations
    save_data_dict["spatial_colocation_tolerance"] = prv.spatial_colocation_tolerance
    save_data_dict[
        "spatial_colocation_station_reference"
    ] = prv.spatial_colocation_station_reference
    save_data_dict[
        "spatial_colocation_station_name"
    ] = prv.spatial_colocation_station_name
    save_data_dict[
        "spatial_colocation_longitude_latitude"
    ] = prv.spatial_colocation_longitude_latitude
    save_data_dict[
        "spatial_colocation_measurement_altitude"
    ] = prv.spatial_colocation_measurement_altitude
    save_data_dict["spatial_colocation_validation"] = prv.spatial_colocation_validation
    save_data_dict[
        "spatial_colocation_validation_tolerance"
    ] = prv.spatial_colocation_validation_tolerance

    # save out dict to .npz file
    np.savez(fname, **save_data_dict)

    # if set_in_memory is active, load and return the variable in memory
    if set_in_memory:
        data = np.load(fname, allow_pickle=True)
        # delete temporary save file after load
        os.remove(fname)
        return data

    return True


def export_netcdf(prv, fname, input_dialogue=False, set_in_memory=False, xarray=False):
    """
    Exports current data and metadata to a standardised NetCDF4 file with optional filtering and resampling.

    Parameters
    ----------
    prv : object
        Instance of the application (Dashboard or Library) containing data and configuration.
    fname : str
        The filename or path for the saved .nc file.
    input_dialogue : bool, optional
        Whether to prompt the user to apply metadata/data filters and temporal colocation.
    set_in_memory : bool, optional
        If True, loads the saved NetCDF back into memory and deletes the physical file.
    xarray : bool, optional
        If True and set_in_memory is True, loads the data using xarray; otherwise uses netCDF4-python.

    Returns
    -------
    data : Dataset, xarray.Dataset, or bool
        Returns the loaded dataset if set_in_memory is True, False if dialogue is cancelled,
        otherwise True on success.
    """

    # import the input dialog of the dashboard
    from .dashboard.components.input_dialog import InputDialog

    # ensure fname has correct extension
    if fname[-3:] != ".nc":
        fname = "{}.nc".format(fname)

    # open dialog to choose if data is filtered or not
    if input_dialogue:
        title = "Export data"
        msg = "Select option"
        options = [
            "Apply metadata filters, data filters, temporal colocation, calibration factor, and resampling to exported data",
            "Do not apply metadata filters, data filters, temporal colocation, calibration factor, and resampling to exported data",
        ]
        dialog = InputDialog(prv, title, msg, options)
        selected_option, okpressed = dialog.selected_option, dialog.okpressed
        if okpressed is False:
            return False
        if selected_option == options[0]:
            apply_filters = True
        elif selected_option == options[1]:
            apply_filters = False
    else:
        apply_filters = True

    # set up some structural variables
    from GHOST_standards import (
        get_standard_data,
        standard_QA_name_to_QA_code,
        standard_data_flag_name_to_data_flag_code,
    )

    # dictionary to map python types to netcdf types
    type_map = {
        np.uint8: "u1",
        np.uint32: "u4",
        object: str,
        np.float32: "f4",
        np.float64: "f8",
    }

    # start file
    fout = Dataset(fname, "w", format="NETCDF4")

    # file contents
    fout.title = "Saved data from Providentia"
    fout.institution = "Barcelona Supercomputing Center"
    fout.source = "Providentia"
    if prv.reading_ghost:
        fout.data_version = prv.ghost_version

    # iterate through networkspecies
    for speci_ii, networkspeci in enumerate(prv.networkspecies):
        # get species
        speci = networkspeci.split("|")[1]

        # get prefix (name of networkspeci) to be added to variable names
        if prv.reading_ghost:
            var_prefix = networkspeci
        else:
            var_prefix = networkspeci.replace("/", "_")

        # get some key variables for speci
        # from the species reference of Providentia, whatever the GHOST version
        parameter_details = prv.parameter_dictionary[speci]
        metadata_format_dict = prv.standard_metadata
        data_format_dict = get_standard_data(parameter_details)

        # get data array
        # if apply_filters is active get the filtered data array
        # also temporally resample data if required
        if apply_filters:
            # get valid station indices
            valid_station_inds = prv.valid_station_inds_temporal_colocation[
                networkspeci
            ][prv.observations_data_label]

            # get filtered data array, cut immediately for valid station inds
            # (subsetting first avoids allocating a full-size copy of the whole
            # networkspeci array: np.take() already returns an independent
            # array, and the temporal colocation NaN mask below only needs to
            # be computed over the selected stations, not the whole array)
            data_array = np.take(
                prv.data_in_memory_filtered[networkspeci], valid_station_inds, axis=1
            )

            # apply NaNs for temporal colocation
            data_array[
                :, prv.temporal_colocation_nans[networkspeci][valid_station_inds]
            ] = np.nan

            # do resampling (if set)
            if prv.resampling_resolution != "None":
                data_array, time_array_resampled = do_resampling(
                    prv, data_array, update=False
                )

            # set time array
            time_array = prv.time_index_after_filter

        # otherwise, take unfiltered array
        else:
            # get valid station indices (all)
            valid_station_inds = np.arange(
                prv.data_in_memory[networkspeci].shape[1], dtype=np.int32
            )

            # get unfiltered data array
            # (.copy() suffices: pure float32 data; kept independent from prv.data_in_memory
            # since this array is handed back to the caller / written out)
            data_array = prv.data_in_memory[networkspeci].copy()

            # if daily or combined forecast need to merge forecast days separated as different models in 1 tiled dimension
            if (prv.daily_forecast) or (prv.combined_forecast):
                # merge forecast days as different models to same dimension (tiled)
                unique_base_data_labels = [
                    label.split("-daily")[0].split("-combined")[0]
                    for label in prv.data_labels
                ]
                data_array = merge_forecast_days(
                    prv,
                    networkspeci,
                    prv.original_data_labels,
                    unique_base_data_labels,
                    data_array,
                )

            # set time array
            time_array = prv.time_index_after_filter

        # set dimensions and variables independent of network / speci on first pass
        if speci_ii == 0:
            # netcdf dimensions
            fout.createDimension("data_label", len(prv.data_labels))
            fout.createDimension("time", len(time_array))
            fout.createDimension("month", len(prv.yearmonths))
            # create resampling resolution if needed
            if (prv.resampling_resolution != "None") & (apply_filters):
                fout.createDimension("time_resampled", len(time_array_resampled))
            # create GHOST variables
            if prv.reading_ghost:
                fout.createDimension(
                    "qa", len(list(standard_QA_name_to_QA_code.keys()))
                )
                fout.createDimension(
                    "flag", len(list(standard_data_flag_name_to_data_flag_code.keys()))
                )
                fout.createDimension(
                    "ghost_data_variable", len(prv.ghost_data_vars_to_read)
                )

            # time
            current_data_type = type_map[data_format_dict["time"]["data_type"]]
            var = fout.createVariable("time", current_data_type, ("time",))
            # set attributes
            if "hourly" in prv.resolution:
                res_str = "hours"
            elif "daily" in prv.resolution:
                res_str = "days"
            elif "monthly" in prv.resolution:
                res_str = "months"
            var.standard_name = data_format_dict["time"]["standard_name"]
            var.long_name = data_format_dict["time"]["long_name"]
            var.units = "{} since {}-{}-01 00:00:00".format(
                res_str, str(prv.start_date)[:4], str(prv.start_date)[4:6]
            )
            msg = "Time in {} since {}-{}-01 00:00 UTC. Time given refers ".format(
                res_str, str(prv.start_date)[:4], str(prv.start_date)[4:6]
            )
            msg += (
                "to the start of the time window the measurement is representative of "
            )
            msg += "(temporal resolution)."
            var.description = msg
            var.axis = "T"
            var.calendar = "standard"
            var.tz = "UTC"
            if prv.resolution in ["3hourly", "6hourly"]:
                time_var = (
                    ((time_array - time_array[0]) / pd.Timedelta(hours=1))
                    .astype(int)
                    .to_numpy()
                )
            else:
                time_var = np.arange(len(time_array))
            var[:] = time_var

            # time resampled - create variable if have resampled data, and apply_filters is active
            if (prv.resampling_resolution != "None") & (apply_filters):
                current_data_type = type_map[data_format_dict["time"]["data_type"]]
                var = fout.createVariable(
                    "time_resampled", current_data_type, ("time_resampled",)
                )
                # set attributes
                if "hourly" in prv.resampling_resolution:
                    res_str = "hours"
                elif "daily" in prv.resampling_resolution:
                    res_str = "days"
                elif "monthly" in prv.resampling_resolution:
                    res_str = "months"
                elif "annual" in prv.resampling_resolution:
                    res_str = "years"

                var.standard_name = data_format_dict["time"]["standard_name"]
                var.long_name = data_format_dict["time"]["long_name"]
                var.units = "{} since {}-{}-01 00:00:00".format(
                    res_str, str(prv.start_date)[:4], str(prv.start_date)[4:6]
                )
                msg = "Time in {} since {}-{}-01 00:00 UTC. Time given refers ".format(
                    res_str, str(prv.start_date)[:4], str(prv.start_date)[4:6]
                )
                msg += "to the start of the time window the measurement is representative of "
                msg += "(temporal resolution)."
                var.description = msg
                var.axis = "T"
                var.calendar = "standard"
                var.tz = "UTC"
                if prv.resampling_resolution in ["3hourly", "6hourly"]:
                    time_var_resampled = (
                        (
                            (time_array_resampled - time_array_resampled[0])
                            / pd.Timedelta(hours=1)
                        )
                        .astype(int)
                        .to_numpy()
                    )
                else:
                    time_var_resampled = np.arange(len(time_array_resampled))
                var[:] = time_var_resampled

            # miscellaneous variables
            var = fout.createVariable("data_labels", str, ("data_label",))
            var.standard_name = "data_labels"
            var.long_name = "data_labels"
            var.description = "Labels associated with each data array, e.g. observations, model_1, etc."
            var[:] = np.array(prv.data_labels)
            # GHOST variables
            if prv.reading_ghost:
                var = fout.createVariable(
                    "ghost_data_variables", str, ("ghost_data_variable",)
                )
                var.standard_name = "ghost_data_variables"
                var.long_name = "ghost_data_variables"
                var.description = "The names of the GHOST data variables used for additional filtering."
                var[:] = np.array(prv.ghost_data_vars_to_read)

        # set networkspeci station dimension
        station_dimension_var = "station_{}".format(var_prefix)
        fout.createDimension(station_dimension_var, len(valid_station_inds))

        # set data variable
        current_data_type = type_map[data_format_dict[speci]["data_type"]]
        # set dimension to be time_resampled if are resampling and apply_filters is active
        if (prv.resampling_resolution != "None") & (apply_filters):
            var = fout.createVariable(
                "{}_data".format(var_prefix),
                current_data_type,
                (
                    "data_label",
                    station_dimension_var,
                    "time_resampled",
                ),
            )
        else:
            var = fout.createVariable(
                "{}_data".format(var_prefix),
                current_data_type,
                (
                    "data_label",
                    station_dimension_var,
                    "time",
                ),
            )

        # set attributes
        var.standard_name = data_format_dict[speci]["standard_name"]
        var.long_name = data_format_dict[speci]["long_name"]
        # the units the values are in: the units of the files for non-GHOST data
        var.units = prv.measurement_units.get(networkspeci, data_format_dict[speci]["units"])
        var.description = data_format_dict[speci]["description"]
        var.resolution = str(prv.resolution)
        var.resampling_resolution = str(prv.resampling_resolution)
        var.start_date = str(prv.start_date)
        var.end_date = str(prv.end_date)
        var.temporal_colocation = str(prv.temporal_colocation)
        var.spatial_colocation = str(prv.spatial_colocation)
        var.filter_species = str(prv.filter_species)
        var.forecast = str(prv.forecast)
        var.calibration_factor = str(prv.calibration_factor)
        var.remove_extreme_stations = str(prv.remove_extreme_stations)
        var.statistic_mode = str(prv.statistic_mode)
        var.statistic_aggregation = str(prv.statistic_aggregation)
        var.periodic_statistic_mode = str(prv.periodic_statistic_mode)
        var.periodic_statistic_aggregation = str(prv.periodic_statistic_aggregation)
        var.timeseries_statistic_aggregation = str(prv.timeseries_statistic_aggregation)
        var.spatial_colocation_tolerance = str(prv.spatial_colocation_tolerance)
        var.spatial_colocation_station_reference = str(
            prv.spatial_colocation_station_reference
        )
        var.spatial_colocation_station_name = str(prv.spatial_colocation_station_name)
        var.spatial_colocation_longitude_latitude = str(
            prv.spatial_colocation_longitude_latitude
        )
        var.spatial_colocation_measurement_altitude = str(
            prv.spatial_colocation_measurement_altitude
        )
        var.spatial_colocation_validation = str(prv.spatial_colocation_validation)
        var.spatial_colocation_validation_tolerance = str(
            prv.spatial_colocation_validation_tolerance
        )
        if prv.reading_ghost:
            var.ghost_version = str(prv.ghost_version)
        var[:] = data_array

        # GHOST data
        if prv.reading_ghost:
            # set GHOST data variable (e.g. coverage)
            var = fout.createVariable(
                "{}_ghost_data".format(networkspeci),
                "f4",
                (
                    "ghost_data_variable",
                    station_dimension_var,
                    "time",
                ),
            )
            # set attributes and data
            var.standard_name = "{}_ghost_data".format(networkspeci)
            var.long_name = "{}_ghost_data".format(networkspeci)
            var.description = "GHOST data variables used for additional filtering."
            var[:] = np.take(
                prv.ghost_data_in_memory[networkspeci], valid_station_inds, axis=1
            )

            # set qa variable
            var = fout.createVariable(
                "{}_qa".format(networkspeci), "u1", ("qa",), fill_value=255
            )
            # set attributes and data
            var.standard_name = "{}_qa".format(networkspeci)
            var.long_name = "{}_qa".format(networkspeci)
            var.description = "GHOST QA flag codes applied to filter data."
            unique_qa = list(np.unique(prv.qa_per_species[speci]))
            padded_unique_qa = np.array(
                [unique_qa + [255] * (fout.dimensions["qa"].size - len(unique_qa))],
                dtype=np.uint8,
            )
            var[:] = padded_unique_qa

            # set flags variable
            var = fout.createVariable(
                "{}_flags".format(networkspeci), "u1", ("flag",), fill_value=255
            )
            # set attributes and data
            var.standard_name = "{}_flags".format(networkspeci)
            var.long_name = "{}_flags".format(networkspeci)
            var.description = (
                "GHOST standardised data reporter flag codes applied to filter data."
            )
            unique_flag = list(np.unique(prv.flags))
            padded_unique_flag = np.array(
                [
                    unique_flag
                    + [255] * (fout.dimensions["flag"].size - len(unique_flag))
                ],
                dtype=np.uint8,
            )
            var[:] = padded_unique_flag

        # save metadata (as individual variables)
        metadata_arr = np.take(
            prv.metadata_in_memory_filtered[networkspeci], valid_station_inds, axis=0
        )
        for metadata_var in metadata_arr.dtype.names:
            current_data_type = type_map[
                metadata_format_dict[metadata_var]["data_type"]
            ]
            var = fout.createVariable(
                "{}_{}".format(var_prefix, metadata_var),
                current_data_type,
                (
                    station_dimension_var,
                    "month",
                ),
            )

            # set attributes
            var.standard_name = metadata_format_dict[metadata_var]["standard_name"]
            var.long_name = metadata_format_dict[metadata_var]["long_name"]
            var.units = metadata_format_dict[metadata_var]["units"]
            var.description = metadata_format_dict[metadata_var]["description"]
            if metadata_var == "longitude":
                var.axis = "X"
            elif metadata_var == "latitude":
                var.axis = "Y"
            if current_data_type is str:
                var[:] = metadata_arr[metadata_var].astype(str)
            else:
                var[:] = metadata_arr[metadata_var]

    # close writing to netCDF
    fout.close()

    # if set_in_memory is active, load and return the variable in memory
    if set_in_memory:
        if xarray:
            data = xr.load_dataset(fname)
        else:
            data = Dataset(fname)

        # delete temporary save file after load
        os.remove(fname)

        return data

    return True

def export_basic_configuration(prv, cname, network=None, species=None, resolution=None,
                               start_date=None, end_date=None, experiment=None,
                               ghost_version=None):
    """
    Generates and writes a minimal configuration file (section DASHBOARD) containing only
    the fields observations, species, resolution, start_date, end_date and experiments.

    Any field that is not passed is taken from the current state of prv.

    Parameters
    ----------
    prv : object
        Instance of the application (Dashboard or Library) providing current state and settings.
    cname : str
        The filename or path for the configuration file to be created.
    network : list of str, optional
        Networks to write, paired by position with species. If None, prv.network is used.
    species : list of str, optional
        Species to write, paired by position with network. If None, prv.species is used.
    resolution : str, optional
        Temporal resolution (e.g. 'hourly', 'daily'). If None, prv.resolution is used.
    start_date : str, optional
        Start date in 'YYYYMMDD' format. If None, prv.start_date is used.
    end_date : str, optional
        End date in 'YYYYMMDD' format (exclusive). If None, prv.end_date is used.
    experiment : str, optional
        Experiment name, coming from model to interpolate on dashboard. If None, it is built
        from prv.experiments as a comma-separated list, followed by the aliases in brackets
        if there are any.
    ghost_version : str, optional
        GHOST version of the observations. If None, prv.ghost_version is used.

    Returns
    -------
    None
        Writes the configuration file to `cname`.
    """

    section = "DASHBOARD"
    subsection = None

    options = {}
    options["section"] = {}
    options["subsection"] = {}

    network = join_unique(prv.network if network is None else network)
    species = join_unique(prv.species if species is None else species)
    resolution = prv.resolution if resolution is None else resolution
    start_date = prv.start_date if start_date is None else start_date
    end_date = prv.end_date if end_date is None else end_date
    ghost_version = prv.ghost_version if ghost_version is None else ghost_version

    if experiment is None and prv.experiments:
        mods = []
        aliases = []
        for mod_raw, mod in prv.experiments.items():
            mods.append(mod_raw)
            if mod_raw != mod:
                aliases.append(mod)
        experiment = ",".join(str(i) for i in mods)
        if len(aliases) > 0:
            alias_str = ",".join(str(i) for i in aliases)
            experiment = "{} ({})".format(experiment, alias_str)

    options["section"] = {
        "observations": network,
        "species": species,
        "resolution": resolution,
        "start_date": start_date,
        "end_date": end_date,
        "experiments": experiment,
        "ghost_version": ghost_version,
    }

    # write .conf file
    write_conf(section, subsection, cname, options)

    return None

def export_configuration(prv, cname, separator="||"):
    """
    Generates and writes a configuration file containing the current application state and user selections.

    Parameters
    ----------
    prv : object
        Instance of the application (Dashboard or Library) providing current state and settings.
    cname : str
        The filename or path for the configuration file to be created.
    separator : str, optional
        The delimiter used to separate 'keep' and 'remove' fields in filter strings.

    Returns
    -------
    bool
        Returns True upon successful writing of the configuration file.
    """

    # if no data was loaded on dashboard, the bounds menu has no species
    if prv.mode not in ["report", "library"]:
        if len(prv.bounds_menu["rangeboxes"]["map_vars"]) == 0:
            raise Exception(
                "Error: No data available for writing. Please click on READ before trying to save any file."
            )

    # load initialisation defaults
    init = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings", "internal", "init.yaml"))
    )
    # load variable defaults
    defaults = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings", "internal", "defaults.yaml"))
    )
    # load modifiable variable defaults
    available_inputs = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings", "available_inputs.yaml"))
    )

    # merge defaults
    merged_defaults = init["required_init"].copy()
    merged_defaults.update(init["empty_init"].copy())
    merged_defaults.update(defaults[prv.mode])
    merged_defaults.update(available_inputs)

    # ensure cname has correct extension
    if cname[-5:] != ".conf":
        cname = "{}.conf".format(cname)

    # set section and subsection names in config file
    if not hasattr(prv, "section"):
        section = "SECTION1"
        subsection = None
    else:
        if "·" in prv.section:
            section = prv.section.split("·")[0]
            subsection = None
        else:
            section = prv.section
            subsection = None

    options = {}
    options["section"] = {}
    options["subsection"] = {}

    # default variables
    network = join_unique(prv.network)
    species = join_unique(prv.species)

    options["section"] = {
        "observations": network,
        "species": species,
        "resolution": prv.resolution,
        "start_date": prv.start_date,
        "end_date": prv.end_date,
    }

    # models
    if prv.experiments:
        mods = []
        aliases = []
        for mod_raw, mod in prv.experiments.items():
            mods.append(mod_raw)
            if mod_raw != mod:
                aliases.append(mod)
        mod_str = ",".join(str(i) for i in mods)
        if len(aliases) > 0:
            alias_str = ",".join(str(i) for i in aliases)
            mod_str = "{} ({})".format(mod_str, alias_str)
        options["section"]["experiments"] = mod_str

    # colocation variables
    options["section"].update(
        {
            "temporal_colocation": prv.temporal_colocation,
            "spatial_colocation": prv.spatial_colocation,
        }
    )

    # filter species
    if len(prv.filter_species) > 0:
        filter_species = str(copy.deepcopy(prv.filter_species))
        filter_species = filter_species.replace("[", "(").replace("]", ")")
        filter_species = filter_species.replace("{", "").replace("}", "")
        filter_species = filter_species.replace("'", "")
        filter_species = filter_species.replace(":", "")
        filter_species = filter_species.replace("|", ":")
        filter_species = filter_species.replace("((", "(")
        filter_species = filter_species.replace("))", ")")
        options["section"].update({"filter_species": filter_species})

    # resampling_resolution
    if prv.resampling_resolution != "None":
        options["section"].update({"resampling_resolution": prv.resampling_resolution})

    # statistic_mode
    if prv.statistic_mode != merged_defaults["statistic_mode"]:
        options["section"].update({"statistic_mode": prv.statistic_mode})

    # statistic_aggregation
    if (
        prv.statistic_aggregation
        != merged_defaults["statistic_aggregation"][prv.statistic_mode]
    ):
        options["section"].update({"statistic_aggregation": prv.statistic_aggregation})

    # calibration_factor
    if len(prv.calibration_factor) > 0:
        calibration_factor = ""
        for factor_ii, (mod, factor) in enumerate(prv.calibration_factor.items()):
            if factor_ii == (len(prv.calibration_factor) - 1):
                calibration_factor += "{} ({})".format(mod, factor)
            else:
                calibration_factor += "{} ({}), ".format(mod, factor)
        options["section"].update({"calibration_factor": calibration_factor})

    # qa
    if prv.mode in ["report", "library"]:
        default_qa = get_default_qa(prv, prv.species[0])
        if set(default_qa) != set(prv.qa):
            options["section"]["qa"] = ",".join(str(i) for i in prv.qa)
    else:
        if set(prv.qa_menu["checkboxes"]["remove_selected"]) != set(
            prv.qa_menu["checkboxes"]["remove_default"]
        ):
            options["section"]["qa"] = ",".join(
                str(i) for i in prv.qa_menu["checkboxes"]["remove_selected"]
            )

    # flags
    if prv.mode in ["report", "library"]:
        if prv.flags:
            options["section"]["flags"] = ",".join(str(i) for i in prv.flags)
    else:
        if prv.flag_menu["checkboxes"]["remove_selected"]:
            options["section"]["flags"] = ",".join(
                str(i) for i in prv.flag_menu["checkboxes"]["remove_selected"]
            )

    # coverage
    coverage_vars = prv.coverage_menu["rangeboxes"]["map_vars"]
    for i, label in enumerate(coverage_vars):
        coverage_limit = prv.coverage_menu["rangeboxes"]["current_lower"][i]
        if float(coverage_limit) != 0:
            options["section"][label] = coverage_limit

    # period
    if (
        prv.period_menu["checkboxes"]["keep_selected"]
        or prv.period_menu["checkboxes"]["remove_selected"]
    ):
        keeps = prv.period_menu["checkboxes"]["keep_selected"]
        removes = prv.period_menu["checkboxes"]["remove_selected"]
        period_str = ""
        if (len(keeps) > 0) & (len(removes) > 0):
            period_str = "keep: {} {} remove: {}".format(
                ",".join(str(i) for i in keeps),
                separator,
                ",".join(str(i) for i in removes),
            )
        elif len(keeps) > 0:
            period_str = "keep: {}".format(",".join(str(i) for i in keeps))
        elif len(removes) > 0:
            period_str = "remove: {}".format(",".join(str(i) for i in removes))
        if period_str:
            options["section"]["period"] = period_str

    # bounds, one per network and species pair (one value when all pairs have the same), left
    # out when they are all the defaults (the species reference limits converted to the units
    # of the data; NaN when they cannot be converted)
    # the pairs are in the order the configuration file pairs "observations" and "species" when
    # read again (a single network or species repeated for each of the others), as the
    # dashboard's networkspecies come from sets, in an order that can change between runs
    bound_networks = list(prv.network)
    bound_species = list(prv.species)
    if len(bound_networks) == 1:
        bound_networks = bound_networks * len(bound_species)
    elif len(bound_species) == 1:
        bound_species = bound_species * len(bound_networks)
    # in the dashboard, from the rows of the bounds menu (one per network and species)
    if prv.mode not in ["report", "library"]:
        rangeboxes = prv.bounds_menu["rangeboxes"]
    bounds = {"lower_bound": [], "upper_bound": []}
    defaults = {"lower_bound": [], "upper_bound": []}
    for network, speci in zip(bound_networks, bound_species):
        networkspeci = "{}|{}".format(network, speci)
        default_lower, default_upper = get_default_bounds(prv, networkspeci)
        defaults["lower_bound"].append(default_lower)
        defaults["upper_bound"].append(default_upper)
        if prv.mode in ["report", "library"]:
            bounds["lower_bound"].append(prv.lower_bound.get(networkspeci, default_lower))
            bounds["upper_bound"].append(prv.upper_bound.get(networkspeci, default_upper))
        elif networkspeci in rangeboxes["map_vars"]:
            networkspeci_ii = rangeboxes["map_vars"].index(networkspeci)
            bounds["lower_bound"].append(rangeboxes["current_lower"][networkspeci_ii])
            bounds["upper_bound"].append(rangeboxes["current_upper"][networkspeci_ii])
        else:
            bounds["lower_bound"].append(default_lower)
            bounds["upper_bound"].append(default_upper)

    for field in ("lower_bound", "upper_bound"):
        is_default = True
        for value, default in zip(bounds[field], defaults[field]):
            value_float = np.float32(value)
            if (value_float != default) and not (np.isnan(value_float) and np.isnan(default)):
                is_default = False
        if not is_default:
            values = [str(value) for value in bounds[field]]
            options["section"][field] = values[0] if len(set(values)) == 1 else ", ".join(values)

    # metadata
    for menu_type in prv.metadata_types:
        # treat ranges first
        for i, label in enumerate(prv.metadata_menu[menu_type]["rangeboxes"]["labels"]):
            lower_cur = prv.metadata_menu[menu_type]["rangeboxes"]["current_lower"][i]
            lower_def = prv.metadata_menu[menu_type]["rangeboxes"]["lower_default"][i]
            upper_cur = prv.metadata_menu[menu_type]["rangeboxes"]["current_upper"][i]
            upper_def = prv.metadata_menu[menu_type]["rangeboxes"]["upper_default"][i]
            # do not write nans
            if (
                (pd.isnull(lower_cur))
                or (pd.isnull(upper_cur))
                or (lower_cur == "nan")
                or (upper_cur == "nan")
            ):
                continue
            # write field if different from default values
            elif (lower_cur != lower_def) or (upper_cur != upper_def):
                options["section"][label] = lower_cur + ", " + upper_cur

        # and then treat the keep/remove
        for label in prv.metadata_menu[menu_type]["navigation_buttons"]["labels"]:
            keeps = prv.metadata_menu[menu_type][label]["checkboxes"]["keep_selected"]
            removes = prv.metadata_menu[menu_type][label]["checkboxes"][
                "remove_selected"
            ]
            metadata_str = ""
            if (len(keeps) > 0) & (len(removes) > 0):
                metadata_str = "keep: {} {} remove: {}".format(
                    ",".join(str(i) for i in keeps),
                    separator,
                    ",".join(str(i) for i in removes),
                )
            elif len(keeps) > 0:
                metadata_str = "keep: {}".format(",".join(str(i) for i in keeps))
            elif len(removes) > 0:
                metadata_str = "remove: {}".format(",".join(str(i) for i in removes))
            if metadata_str:
                options["section"][label] = metadata_str

    # map extent
    if prv.map_extent:
        if prv.map_extent != [-180.0, 180.0, -90.0, 90.0]:
            options["section"]["map_extent"] = ",".join(str(i) for i in prv.map_extent)

    # active dashboard plots
    if prv.dashboard_plots != merged_defaults["dashboard_plots"]:
        options["section"]["dashboard_plots"] = ",".join(
            str(i) for i in prv.dashboard_plots
        )

    # report plots (a single named preset, e.g. "standard", or a list of
    # plots given directly - either way always a list by this point, see
    # ProvConfiguration.parse_parameter())
    if prv.report_plots and (prv.report_plots != merged_defaults["report_plots"]):
        options["section"]["report_plots"] = ",".join(
            str(i) for i in prv.report_plots
        )

    # generic plots (same shape as report_plots/dashboard_plots above)
    if prv.plots and (prv.plots != merged_defaults["plots"]):
        options["section"]["plots"] = ",".join(str(i) for i in prv.plots)

    # plot_characteristics_filename
    if (
        prv.plot_characteristics_filename
        != join(PROVIDENTIA_ROOT, "settings/plot_characteristics.yaml")
    ) & (prv.plot_characteristics_filename != ""):
        options["section"].update(
            {"plot_characteristics_filename": prv.plot_characteristics_filename}
        )

    # add each variable to be writen out if: 
    # not a variable that should not be written, 
    # if value not default value, not already written out, 
    # not None or empty str, and not empty list/dict
    for var, default_val in merged_defaults.items():
        default_val = str(copy.deepcopy(default_val))
        current_val = str(copy.deepcopy(getattr(prv, var)))
        if (
            (var not in merged_defaults["non_writing_vars"])
            & (current_val != default_val)
            & (var not in options["section"])
            & (
                (current_val != "None")
                & (current_val != "")
                & (current_val != "[]")
                & (current_val != "{}")
            )
        ):
            options["section"].update({var: current_val})

    # write .conf file
    write_conf(section, subsection, cname, options)

    return True
