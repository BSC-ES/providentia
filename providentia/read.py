""" Class for reading data into memory """

import copy
import ctypes
import datetime
import multiprocessing
import os
import sys

from dateutil.relativedelta import relativedelta
from netCDF4 import Dataset, chartostring
import numpy as np
import pandas as pd
import yaml

from providentia.auxiliar import (
    CURRENT_PATH,
    join,
    get_conversion_factor,
    get_standard_units,
)
from .dashboard.fields_menus import (
    init_coverage,
    init_period,
    init_metadata,
    update_coverage_fields,
    update_period_fields,
    update_metadata_fields,
    coverage_conf,
    period_conf,
    metadata_conf,
)
from .plotting.plot_aux import update_plotting_parameters
from .read_aux import (
    add_forecast_suffix,
    apply_ghost_version_fields,
    check_for_ghost,
    get_default_qa,
    get_forecast_run_mask,
    get_frequency_code,
    get_gridded_model_base_data_labels,
    get_map_lead_days,
    get_data_label_lead_day,
    get_model_id,
    get_yearmonths_to_read,
    is_gridded_model_forecast,
    init_shared_vars_read_netcdf_data,
    model_file_overlaps_period,
    read_netcdf_data,
    read_netcdf_metadata,
    remove_forecast_suffix,
    replace_forecast_suffix,
    check_forecast_dimension,
    time_var_to_asi8,
)
from .spatial_colocation import SpatialColocation
from .warnings_prv import show_message

# get current path and providentia root path
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])


class DataReader:
    """Class for reading data into memory"""

    def __init__(self, read_instance):
        """
        Initialise the DataReader instance.

        Parameters
        ----------
        read_instance : object
            An object instance to be updated with data reading configurations and state.
        """

        self.read_instance = read_instance

    def read_setup(self, operations, models_to_remove=None, models_to_read=None):
        """
        Setup structures for read of new observational/model data and then perform read.

        Parameters
        ----------
        operations : list
            A list of instructions on how to adjust data structures (e.g., 'reset', 'read_left', 'cut_right').
        models_to_remove : list, optional
            A list of models to remove from arrays.
        models_to_read : list, optional
            A list of models to add to arrays.
        """

        # changing time dimension ?
        if (
            ("reset" in operations)
            or ("read_left" in operations)
            or ("read_right" in operations)
            or ("cut_left" in operations)
            or ("cut_right" in operations)
        ):
            # if reset is not in operations then cannot be reading from conf file
            if "reset" not in operations:
                self.read_instance.from_conf = False

            # determine if reading GHOST or non-GHOST
            self.read_instance.reading_ghost = check_for_ghost(
                self.read_instance.network[0]
            )
            # fields of the GHOST version for GHOST observations, of the species reference otherwise
            apply_ghost_version_fields(self.read_instance)

            # re-initialise and update fields for active resolution
            init_coverage(self.read_instance)
            init_period(self.read_instance)
            update_coverage_fields(self.read_instance)
            update_period_fields(self.read_instance)
            # if loading from a conf file then load new fields
            if self.read_instance.from_conf:
                coverage_conf(self.read_instance)
                period_conf(self.read_instance)

            # get active frequency code
            self.read_instance.active_frequency_code = get_frequency_code(
                self.read_instance.resolution
            )

            # get time array
            self.read_instance.time_array = pd.date_range(
                start=datetime.datetime(
                    int(str(self.read_instance.start_date)[:4]),
                    int(str(self.read_instance.start_date)[4:6]),
                    int(str(self.read_instance.start_date)[6:8]),
                ),
                end=datetime.datetime(
                    int(str(self.read_instance.end_date)[:4]),
                    int(str(self.read_instance.end_date)[4:6]),
                    int(str(self.read_instance.end_date)[6:8]),
                ),
                freq=self.read_instance.active_frequency_code,
            )[:-1]

            # show warning when the data consists only of less than 2 timesteps
            if len(self.read_instance.time_array) < 2:
                self.read_instance.invalid_read = True
                msg = "Extend the time range or enhance the resolution (e.g. from monthly to daily) to create plots. "
                msg += (
                    "Plots will only be created when period is longer than 2 timesteps."
                )
                show_message(self.read_instance, msg)
                if (self.read_instance.from_conf) and (
                    self.read_instance.mode not in ["report", "library"]
                ):
                    error = "Error: Providentia will not be launched."
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                elif self.read_instance.mode == "report":
                    error = "Error: Report will not be created."
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                elif self.read_instance.mode == "library":
                    error = "Error: Data cannot be read."
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                else:
                    self.read_instance.first_read = True
                    return
            else:
                # get list of extra networkspecies to read, used for filtering data
                # read only networkspecies not present in current networkspecies to read
                self.read_instance.filter_networkspecies = []
                if self.read_instance.filter_species:
                    for networkspeci in self.read_instance.filter_species:
                        if networkspeci not in self.read_instance.networkspecies:
                            self.read_instance.filter_networkspecies.append(
                                networkspeci
                            )

                    # do not update data bounds for current networkspecies
                    filter_species = copy.deepcopy(self.read_instance.filter_species)
                    for networkspeci in filter_species:
                        if networkspeci in self.read_instance.networkspecies:
                            msg = "The current network-species ({}) cannot be selected as a filter species. ".format(
                                networkspeci
                            )
                            msg += "If you want to change its data bounds, use the lower and upper bounds parameters."
                            show_message(self.read_instance, msg)
                            del self.read_instance.filter_species[networkspeci]

                # get yearmonths in data range (incomplete months are removed for monthly resolution)
                self.read_instance.yearmonths = list(
                    np.unique(
                        [
                            "{}0{}".format(dti.year, dti.month)
                            if len(str(dti.month)) == 1
                            else "{}{}".format(dti.year, dti.month)
                            for dti in self.read_instance.time_array
                        ]
                    )
                )

                # get time array as integer timestamps
                # make sure time array is always in nanoseconds
                # pandas >= 3.0.0 considers the time units to be microseconds (us) instead of nanoseconds (ns)
                self.read_instance.timestamp_array = self.read_instance.time_array.as_unit("ns").asi8

                # get N indices per yearmonth
                self.read_instance.N_inds_per_yearmonth = np.array(
                    [
                        np.count_nonzero(
                            np.all(
                                [
                                    self.read_instance.time_array
                                    >= datetime.datetime.strptime(
                                        start_yyyymm + "01", "%Y%m%d"
                                    ),
                                    self.read_instance.time_array
                                    < datetime.datetime.strptime(
                                        self.read_instance.yearmonths[month_ii + 1]
                                        + "01",
                                        "%Y%m%d",
                                    ),
                                ],
                                axis=0,
                            )
                        )
                        if month_ii != (len(self.read_instance.yearmonths) - 1)
                        else np.count_nonzero(
                            self.read_instance.time_array
                            >= datetime.datetime.strptime(start_yyyymm + "01", "%Y%m%d")
                        )
                        for month_ii, start_yyyymm in enumerate(
                            self.read_instance.yearmonths
                        )
                    ]
                )

                # get N indices per year
                self.read_instance.N_inds_per_year = np.array(
                    [
                        np.count_nonzero(
                            np.all(
                                [
                                    self.read_instance.time_array
                                    >= datetime.datetime.strptime(
                                        str(year) + "0101", "%Y%m%d"
                                    ),
                                    self.read_instance.time_array
                                    < datetime.datetime.strptime(
                                        str(year + 1) + "0101", "%Y%m%d"
                                    ),
                                ],
                                axis=0,
                            )
                        )
                        for year in np.unique(
                            [
                                int(str(yyyymm)[:4])
                                for yyyymm in self.read_instance.yearmonths
                            ]
                        )
                    ]
                )

                # get unique basic metadata across networkspecies
                # for this step include filter networkspecies
                self.read_instance.invalid_read = False
                self.read_basic_metadata()

                # in the dashboard, networks and species that share no station are not read
                if self.read_instance.invalid_read:
                    if self.read_instance.from_conf:
                        error = "Error: Providentia will not be launched."
                        self.read_instance.logger.error(error)
                        sys.exit(1)
                    return

                # iterate through station_references per networkspecies
                # if have 0 valid stations then drop
                for (
                    networkspeci,
                    stn_refs,
                ) in self.read_instance.station_references.items():
                    if len(stn_refs) == 0:
                        if networkspeci in self.read_instance.networkspecies:
                            self.read_instance.networkspecies.remove(networkspeci)
                            self.read_instance.species.remove(
                                networkspeci.split("|")[1]
                            )
                            msg = "There is no available observational data for the network|species: {}. Dropping.".format(
                                networkspeci
                            )
                            show_message(self.read_instance, msg)
                        elif networkspeci in self.read_instance.filter_networkspecies:
                            self.read_instance.filter_networkspecies.remove(
                                networkspeci
                            )
                            del self.read_instance.filter_species[networkspeci]
                            msg = "There is no available observational data for the filter network|species: {}. Dropping.".format(
                                networkspeci
                            )
                            show_message(self.read_instance, msg)

                # if have zero networkspecies left, then return with invalid_read
                if len(self.read_instance.networkspecies) == 0:
                    self.read_instance.invalid_read = True
                    return

                # set invalid_read to be False if have data to read
                self.read_instance.invalid_read = False

        # need to reset all data structures
        if "reset" in operations:
            # uninitialise filter object
            if self.read_instance.mode not in ["report", "library"]:
                self.read_instance.mpl_canvas.filter_data = None

            # get list of yearmonths to read
            yearmonths_to_read = get_yearmonths_to_read(
                self.read_instance.yearmonths,
                self.read_instance.start_date,
                self.read_instance.end_date,
                self.read_instance.resolution,
            )

            # check if any of the model data has a forecast dimension to handle
            # only for report / library modes as dashboard handled previously
            if self.read_instance.mode in ["report", "library"]:
                self.read_instance.original_data_labels = copy.deepcopy(
                    self.read_instance.data_labels
                )
                self.read_instance.original_data_labels_raw = copy.deepcopy(
                    self.read_instance.data_labels_raw
                )
                self.read_instance.original_models = copy.deepcopy(
                    self.read_instance.experiments
                )

                self.check_forecast(yearmonths_to_read=yearmonths_to_read)
                (
                    self.read_instance.data_labels,
                    self.read_instance.data_labels_raw,
                    self.read_instance.experiments,
                ) = self.update_forecast_indices(init=True, show_warnings=True)

            # create data in memory array
            self.read_instance.data_in_memory = {
                networkspeci: np.full(
                    (
                        len(self.read_instance.data_labels),
                        len(self.read_instance.station_references[networkspeci]),
                        len(self.read_instance.time_array),
                    ),
                    np.nan,
                    dtype=np.float32,
                )
                for networkspeci in self.read_instance.networkspecies
            }

            # filter data (if active)
            if self.read_instance.filter_species:
                self.read_instance.filter_data_in_memory = {
                    networkspeci: np.full(
                        (
                            len(self.read_instance.station_references[networkspeci]),
                            len(self.read_instance.time_array),
                        ),
                        np.nan,
                        dtype=np.float32,
                    )
                    for networkspeci in self.read_instance.filter_networkspecies
                }

            else:
                self.read_instance.filter_data_in_memory = {}

            # get resolution for getting selection of coverage variables
            if self.read_instance.resolution in ["hourly", "hourly_instantaneous"]:
                resolution = "hourly"
            elif self.read_instance.resolution in [
                "daily",
                "3hourly",
                "6hourly",
                "3hourly_instantaneous",
                "6hourly_instantaneous",
            ]:
                resolution = "daily"
            elif self.read_instance.resolution == "monthly":
                resolution = "monthly"

            # set GHOST variables and metadata to read
            if self.read_instance.reading_ghost:
                # get list of GHOST variables to read (set by ghost_features variable)
                # load ghost_feature.yaml
                ghost_features = yaml.safe_load(
                    open(
                        join(
                            PROVIDENTIA_ROOT,
                            "settings",
                            "internal",
                            "ghost_features.yaml",
                        )
                    )
                )
                wanted_ghost_features = ghost_features[
                    self.read_instance.ghost_features
                ]

                # get list of GHOST metadata variables to read
                if wanted_ghost_features["metadata"][0] == "all":
                    ghost_metadata_vars_to_read = list(
                        self.read_instance.standard_metadata.keys()
                    )
                else:
                    ghost_metadata_vars_to_read = wanted_ghost_features["metadata"]
                self.read_instance.metadata_vars_to_read = [
                    key
                    for key in ghost_metadata_vars_to_read
                    if key in self.read_instance.standard_metadata and not pd.isnull(
                        self.read_instance.standard_metadata[key]["metadata_type"]
                    )
                ]
                self.read_instance.metadata_dtype = [
                    (key, self.read_instance.standard_metadata[key]["data_type"])
                    for key in self.read_instance.metadata_vars_to_read
                ]

                # want all variables?
                if wanted_ghost_features["variables"][0] == "all":
                    # add coverage variables
                    if (
                        float(".".join(self.read_instance.ghost_version.split(".")[:2]))
                        < 1.6
                    ):
                        self.read_instance.ghost_data_vars_to_read = [
                            var
                            for var in self.read_instance.coverage_info["ghost"][
                                resolution
                            ]["map_vars_old"]
                            if "native" in var
                        ]
                    else:
                        self.read_instance.ghost_data_vars_to_read = [
                            var
                            for var in self.read_instance.coverage_info["ghost"][
                                resolution
                            ]["map_vars"]
                            if "native" in var
                        ]

                    # add period codes
                    self.read_instance.ghost_data_vars_to_read.append("season_code")
                    if self.read_instance.resolution != "monthly":
                        self.read_instance.ghost_data_vars_to_read.append(
                            "weekday_weekend_code"
                        )
                    if self.read_instance.resolution not in ["monthly", "daily"]:
                        self.read_instance.ghost_data_vars_to_read.append(
                            "day_night_code"
                        )

                # want no variables?
                elif wanted_ghost_features["variables"][0] == "none":
                    self.read_instance.ghost_data_vars_to_read = []

                # otherwise, take set variables
                else:
                    self.read_instance.ghost_data_vars_to_read = wanted_ghost_features[
                        "variables"
                    ]

                # initialise data in memory for GHOST with NaN for these variables
                self.read_instance.ghost_data_in_memory = {
                    networkspeci: np.full(
                        (
                            len(self.read_instance.ghost_data_vars_to_read),
                            len(self.read_instance.station_references[networkspeci]),
                            len(self.read_instance.time_array),
                        ),
                        np.nan,
                        dtype=np.float32,
                    )
                    for networkspeci in self.read_instance.networkspecies
                }

                # get valid coverage variables
                if (
                    float(".".join(self.read_instance.ghost_version.split(".")[:2]))
                    < 1.6
                ):
                    coverage_valid_vars = self.read_instance.coverage_info["ghost"][
                        resolution
                    ]["map_vars_old"]
                else:
                    coverage_valid_vars = self.read_instance.coverage_info["ghost"][
                        resolution
                    ]["map_vars"]

            # set metadata to read for non-GHOST data
            else:
                self.read_instance.ghost_data_in_memory = {}
                self.read_instance.ghost_data_vars_to_read = []
                if (
                    float(".".join(self.read_instance.ghost_version.split(".")[:2]))
                    < 1.6
                ):
                    coverage_valid_vars = self.read_instance.coverage_info["nonghost"][
                        resolution
                    ]["map_vars_old"]
                else:
                    coverage_valid_vars = self.read_instance.coverage_info["nonghost"][
                        resolution
                    ]["map_vars"]

                # set metadata to read
                self.read_instance.metadata_vars_to_read = [
                    key
                    for key in self.read_instance.nonghost_metadata_vars_to_read
                    if not pd.isnull(
                        self.read_instance.standard_metadata[key]["metadata_type"]
                    )
                ]
                self.read_instance.metadata_dtype = [
                    (key, self.read_instance.standard_metadata[key]["data_type"])
                    for key in self.read_instance.nonghost_metadata_vars_to_read
                ]

            # set metadata in memory
            self.read_instance.metadata_in_memory = {
                networkspeci: np.full(
                    (
                        len(
                            self.read_instance.station_references[
                                "{}".format(networkspeci)
                            ]
                        ),
                        len(self.read_instance.yearmonths),
                    ),
                    np.nan,
                    dtype=self.read_instance.metadata_dtype,
                )
                for networkspeci in self.read_instance.networkspecies
            }

            # show warning when there is a non-defined field if launching from a config file
            if hasattr(self.read_instance, "non_default_fields_per_section"):
                # get all the valid args in one list
                period_set = ["period"] if self.read_instance.reading_ghost else []
                valid_fields = (
                    self.read_instance.metadata_vars_to_read
                    + self.read_instance.ghost_data_vars_to_read
                    + period_set
                    + coverage_valid_vars
                )

                # remove all the valid fields from the invalid field list
                self.read_instance.invalid_fields = {
                    field_name: fields - set(valid_fields)
                    for field_name, fields in self.read_instance.non_default_fields_per_section.items()
                    if field_name == self.read_instance.section
                    or field_name.startswith(self.read_instance.section + "·")
                }

                # show warning if there's an invalid field
                invalid_var = [
                    f"""{i} ('{"', '".join(j)}')"""
                    for i, j in self.read_instance.invalid_fields.items()
                    if j
                ]
                if invalid_var:
                    msg = f"Invalid field(s) in configuration file {self.read_instance.config.split('/')[-1]}. "
                    msg += f"Section(s) and Field(s): {', '.join(invalid_var)}."
                    show_message(self.read_instance, msg)

                    # delete from instance all invalid fields from the configuration file
                    for (
                        section_invalid_fields
                    ) in self.read_instance.invalid_fields.values():
                        for k in section_invalid_fields:
                            # control if the atribute exists because in report mode the subsection ones are not set yet
                            if hasattr(self.read_instance, k):
                                delattr(self.read_instance, k)

            # read data
            self.read_data(yearmonths_to_read, self.read_instance.data_labels)

            # update measurement units per network and species, as two networks of a species
            # can have their data in different units
            # non-GHOST: the units of the files, written in standard format
            if not self.read_instance.reading_ghost:
                self.read_instance.measurement_units = {}
                for networkspeci in self.read_instance.networkspecies:
                    speci = networkspeci.split("|")[1]
                    input_units = self.read_instance.nonghost_units[networkspeci]
                    standard_parameter_speci = self.read_instance.parameter_dictionary[speci]
                    standard_input_units = get_standard_units(
                        input_units, standard_parameter_speci
                    )
                    if "Error:" in standard_input_units:
                        self.read_instance.logger.error(standard_input_units)
                        sys.exit(1)
                    self.read_instance.measurement_units[networkspeci] = standard_input_units
            # GHOST: the standard units of each species, from the parameter dictionary
            else:
                self.read_instance.measurement_units = {
                    networkspeci: self.read_instance.parameter_dictionary[
                        networkspeci.split("|")[1]
                    ]["standard_units"]
                    for networkspeci in self.read_instance.networkspecies
                }

            # update plotting parameters colours, zorder and model grid edges
            update_plotting_parameters(self.read_instance)

        # need to read on left / read on right / cut on left / cut on right (for dashboard)
        if (
            ("read_left" in operations)
            or ("read_right" in operations)
            or ("cut_left" in operations)
            or ("cut_right" in operations)
        ):
            # if station references array has changed then as cutting / appending to
            # need to rearrange existing metadata/data arrays accordingly
            if not np.array_equal(
                self.read_instance.previous_station_references[
                    self.read_instance.networkspecies[0]
                ],
                self.read_instance.station_references[
                    self.read_instance.networkspecies[0]
                ],
            ):
                # get indices of stations in previous station references array in current station references array
                old_station_inds = np.where(
                    np.in1d(
                        self.read_instance.previous_station_references[
                            self.read_instance.networkspecies[0]
                        ],
                        self.read_instance.station_references[
                            self.read_instance.networkspecies[0]
                        ],
                    )
                )[0]

                # get indices of stations in current station references array
                # that were in previous station references array
                new_station_inds = np.where(
                    np.in1d(
                        self.read_instance.station_references[
                            self.read_instance.networkspecies[0]
                        ],
                        self.read_instance.previous_station_references[
                            self.read_instance.networkspecies[0]
                        ],
                    )
                )[0]

                # rearrange metadata station dimension
                new_metadata_in_memory = np.full(
                    (
                        len(
                            self.read_instance.station_references[
                                self.read_instance.networkspecies[0]
                            ]
                        ),
                        len(self.read_instance.previous_yearmonths),
                    ),
                    np.nan,
                    dtype=self.read_instance.metadata_dtype,
                )
                new_metadata_in_memory[
                    new_station_inds, :
                ] = self.read_instance.metadata_in_memory[
                    self.read_instance.networkspecies[0]
                ][
                    old_station_inds, :
                ]
                self.read_instance.metadata_in_memory[
                    self.read_instance.networkspecies[0]
                ] = new_metadata_in_memory

                # rearrage data array station dimension
                new_data_in_memory = np.full(
                    (
                        len(self.read_instance.previous_data_labels),
                        len(
                            self.read_instance.station_references[
                                self.read_instance.networkspecies[0]
                            ]
                        ),
                        len(self.read_instance.previous_time_array),
                    ),
                    np.nan,
                    dtype=np.float32,
                )
                # put the old data into new array in the correct positions
                new_data_in_memory[
                    :, new_station_inds, :
                ] = self.read_instance.data_in_memory[
                    self.read_instance.networkspecies[0]
                ][
                    :, old_station_inds, :
                ]
                # overwrite data array with reshaped version
                self.read_instance.data_in_memory[
                    self.read_instance.networkspecies[0]
                ] = new_data_in_memory

                # rearrage filter data array station dimension
                # iterate through all filter networkspecies
                if self.read_instance.filter_species:
                    for filter_networkspeci in self.read_instance.filter_networkspecies:
                        new_filter_data_in_memory = np.full(
                            (
                                len(
                                    self.read_instance.station_references[
                                        filter_networkspeci
                                    ]
                                ),
                                len(self.read_instance.previous_time_array),
                            ),
                            np.nan,
                            dtype=np.float32,
                        )
                        # put the old data into new array in the correct positions
                        new_filter_data_in_memory[
                            new_station_inds, :
                        ] = self.read_instance.filter_data_in_memory[
                            filter_networkspeci
                        ][
                            old_station_inds, :
                        ]
                        # overwrite data array with reshaped version
                        self.read_instance.filter_data_in_memory[
                            filter_networkspeci
                        ] = new_filter_data_in_memory

                # rearrage ghost data array station dimension
                if self.read_instance.reading_ghost:
                    new_ghost_data_in_memory = np.full(
                        (
                            len(self.read_instance.ghost_data_vars_to_read),
                            len(
                                self.read_instance.station_references[
                                    self.read_instance.networkspecies[0]
                                ]
                            ),
                            len(self.read_instance.previous_time_array),
                        ),
                        np.nan,
                        dtype=np.float32,
                    )
                    # put the old ghost data into new array in the correct positions
                    new_ghost_data_in_memory[
                        :, new_station_inds, :
                    ] = self.read_instance.ghost_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ][
                        :, old_station_inds, :
                    ]
                    # overwrite ghost data array with reshaped version
                    self.read_instance.ghost_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = new_ghost_data_in_memory

            # need to cut on left / cut on right
            if ("cut_left" in operations) or ("cut_right" in operations):
                # set default edge limits as current edges
                data_left_edge_ind = 0
                data_right_edge_ind = len(self.read_instance.previous_time_array)

                metadata_left_edge_ind = 0
                metadata_right_edge_ind = len(self.read_instance.previous_yearmonths)

                # need to cut on left data edge?
                if "cut_left" in operations:
                    data_left_edge_ind = np.where(
                        self.read_instance.previous_time_array
                        == self.read_instance.time_array[0]
                    )[0][0]
                    str_first_yearmonth = str(self.read_instance.yearmonths[0])
                    str_previous_first_yearmonth = str(
                        self.read_instance.previous_yearmonths[0]
                    )
                    monthly_relative_delta = relativedelta(
                        datetime.datetime(
                            int(str_first_yearmonth[:4]),
                            int(str_first_yearmonth[4:6]),
                            1,
                            0,
                            0,
                        ),
                        datetime.datetime(
                            int(str_previous_first_yearmonth[:4]),
                            int(str_previous_first_yearmonth[4:6]),
                            1,
                            0,
                            0,
                        ),
                    )
                    metadata_left_edge_ind = (
                        monthly_relative_delta.years * 12
                    ) + monthly_relative_delta.months

                # need to cut on right data edge?
                if "cut_right" in operations:
                    data_right_edge_ind = (
                        np.where(
                            self.read_instance.previous_time_array
                            == self.read_instance.time_array[-1]
                        )[0][0]
                        + 1
                    )
                    str_last_yearmonth = str(self.read_instance.yearmonths[-1])
                    str_previous_last_yearmonth = str(
                        self.read_instance.previous_yearmonths[-1]
                    )
                    monthly_relative_delta = relativedelta(
                        datetime.datetime(
                            int(str_previous_last_yearmonth[:4]),
                            int(str_previous_last_yearmonth[4:6]),
                            1,
                            0,
                            0,
                        ),
                        datetime.datetime(
                            int(str_last_yearmonth[:4]),
                            int(str_last_yearmonth[4:6]),
                            1,
                            0,
                            0,
                        ),
                    )
                    metadata_right_edge_ind = metadata_right_edge_ind - (
                        (monthly_relative_delta.years * 12)
                        + monthly_relative_delta.months
                    )

                # cut edges of metadata array
                if metadata_left_edge_ind == metadata_right_edge_ind:
                    self.read_instance.metadata_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = self.read_instance.metadata_in_memory[
                        self.read_instance.networkspecies[0]
                    ][
                        :, [metadata_left_edge_ind]
                    ]
                else:
                    self.read_instance.metadata_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = self.read_instance.metadata_in_memory[
                        self.read_instance.networkspecies[0]
                    ][
                        :, metadata_left_edge_ind:metadata_right_edge_ind
                    ]

                # cut edges of data array
                self.read_instance.data_in_memory[
                    self.read_instance.networkspecies[0]
                ] = self.read_instance.data_in_memory[
                    self.read_instance.networkspecies[0]
                ][
                    :, :, data_left_edge_ind:data_right_edge_ind
                ]

                # cut edges of filter data array
                if self.read_instance.filter_species:
                    self.read_instance.filter_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = self.read_instance.filter_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ][
                        :, data_left_edge_ind:data_right_edge_ind
                    ]

                # cut edges of ghost data array
                if self.read_instance.reading_ghost:
                    self.read_instance.ghost_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = self.read_instance.ghost_data_in_memory[
                        self.read_instance.networkspecies[0]
                    ][
                        :, :, data_left_edge_ind:data_right_edge_ind
                    ]

            # need to read on left / read on right
            if ("read_left" in operations) or ("read_right" in operations):
                # save list of all yearmonths to read on both edges
                all_yearmonths_to_read = []

                # need to read on left
                if "read_left" in operations:
                    # get n number of new elements on left edge
                    if self.read_instance.previous_time_array.size > 0:
                        n_new_left_data_inds = np.where(
                            self.read_instance.time_array
                            == self.read_instance.previous_time_array[0]
                        )[0][0]
                    else:
                        n_new_left_data_inds = len(self.read_instance.time_array)

                    # get list of yearmonths to read
                    yearmonths_to_read = get_yearmonths_to_read(
                        self.read_instance.yearmonths,
                        self.read_instance.start_date,
                        self.read_instance.previous_start_date,
                        self.read_instance.resolution,
                    )

                    # count number of yermonths not in previous yearmonths
                    n_new_yearmonths = np.count_nonzero(
                        ~np.isin(
                            yearmonths_to_read, self.read_instance.previous_yearmonths
                        )
                    )

                    # add space for new data on left edge of the metadata array (if needed)
                    if n_new_yearmonths > 0:
                        self.read_instance.metadata_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                np.full(
                                    (
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_yearmonths,
                                    ),
                                    np.nan,
                                    dtype=self.read_instance.metadata_dtype,
                                ),
                                self.read_instance.metadata_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                            ),
                            axis=1,
                        )

                    # insert space for new data on left edge of the data array
                    self.read_instance.data_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = np.concatenate(
                        (
                            np.full(
                                (
                                    len(self.read_instance.previous_data_labels),
                                    len(
                                        self.read_instance.station_references[
                                            self.read_instance.networkspecies[0]
                                        ]
                                    ),
                                    n_new_left_data_inds,
                                ),
                                np.nan,
                                dtype=np.float32,
                            ),
                            self.read_instance.data_in_memory[
                                self.read_instance.networkspecies[0]
                            ],
                        ),
                        axis=2,
                    )

                    # add space for new data on left edge of the filter data array
                    if self.read_instance.filter_species:
                        self.read_instance.filter_data_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                np.full(
                                    (
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_left_data_inds,
                                    ),
                                    np.nan,
                                    dtype=np.float32,
                                ),
                                self.read_instance.filter_data_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                            ),
                            axis=1,
                        )

                    # insert space for new ghost data on left edge of the ghost data array
                    if self.read_instance.reading_ghost:
                        self.read_instance.ghost_data_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                np.full(
                                    (
                                        len(self.read_instance.ghost_data_vars_to_read),
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_left_data_inds,
                                    ),
                                    np.nan,
                                    dtype=np.float32,
                                ),
                                self.read_instance.ghost_data_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                            ),
                            axis=2,
                        )

                    # add yearmonths_to_read to list for both edges
                    all_yearmonths_to_read.extend(yearmonths_to_read)

                # need to read on right
                if "read_right" in operations:
                    # get n number of new elements on right edge
                    if self.read_instance.previous_time_array.size > 0:
                        n_new_right_data_inds = (
                            len(self.read_instance.time_array) - 1
                        ) - np.where(
                            self.read_instance.time_array
                            == self.read_instance.previous_time_array[-1]
                        )[
                            0
                        ][
                            0
                        ]
                    else:
                        n_new_right_data_inds = len(self.read_instance.time_array)

                    # get list of yearmonths to read
                    yearmonths_to_read = get_yearmonths_to_read(
                        self.read_instance.yearmonths,
                        self.read_instance.previous_end_date,
                        self.read_instance.end_date,
                        self.read_instance.resolution,
                    )

                    # count number of yermonths not in previous yearmonths
                    n_new_yearmonths = np.count_nonzero(
                        ~np.isin(
                            yearmonths_to_read, self.read_instance.previous_yearmonths
                        )
                    )

                    # add space for new data on right edge of the metadata array (if needed)
                    if n_new_yearmonths > 0:
                        self.read_instance.metadata_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                self.read_instance.metadata_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                                np.full(
                                    (
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_yearmonths,
                                    ),
                                    np.nan,
                                    dtype=self.read_instance.metadata_dtype,
                                ),
                            ),
                            axis=1,
                        )

                    # insert space for new data on right edge of the data array
                    self.read_instance.data_in_memory[
                        self.read_instance.networkspecies[0]
                    ] = np.concatenate(
                        (
                            self.read_instance.data_in_memory[
                                self.read_instance.networkspecies[0]
                            ],
                            np.full(
                                (
                                    len(self.read_instance.previous_data_labels),
                                    len(
                                        self.read_instance.station_references[
                                            self.read_instance.networkspecies[0]
                                        ]
                                    ),
                                    n_new_right_data_inds,
                                ),
                                np.nan,
                                dtype=np.float32,
                            ),
                        ),
                        axis=2,
                    )

                    # insert space for new data on right edge of the filter data array
                    if self.read_instance.filter_species:
                        self.read_instance.filter_data_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                self.read_instance.filter_data_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                                np.full(
                                    (
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_right_data_inds,
                                    ),
                                    np.nan,
                                    dtype=np.float32,
                                ),
                            ),
                            axis=1,
                        )

                    # insert space for new ghost data on right edge of the ghost data array
                    if self.read_instance.reading_ghost:
                        self.read_instance.ghost_data_in_memory[
                            self.read_instance.networkspecies[0]
                        ] = np.concatenate(
                            (
                                self.read_instance.ghost_data_in_memory[
                                    self.read_instance.networkspecies[0]
                                ],
                                np.full(
                                    (
                                        len(self.read_instance.ghost_data_vars_to_read),
                                        len(
                                            self.read_instance.station_references[
                                                self.read_instance.networkspecies[0]
                                            ]
                                        ),
                                        n_new_right_data_inds,
                                    ),
                                    np.nan,
                                    dtype=np.float32,
                                ),
                            ),
                            axis=2,
                        )

                    # add yearmonths_to_read to list for both edges
                    all_yearmonths_to_read.extend(yearmonths_to_read)

                # read data
                self.read_data(all_yearmonths_to_read, self.read_instance.data_labels)

        # need to remove model/s ?
        if "remove_mod" in operations:
            # get indices of models to remove
            models_to_remove_inds = [
                self.read_instance.previous_data_labels.index(model)
                for model in models_to_remove
            ]

            # remove model data (for every network / species in memory)
            for networkspeci in self.read_instance.networkspecies:
                self.read_instance.data_in_memory[networkspeci] = np.delete(
                    self.read_instance.data_in_memory[networkspeci],
                    models_to_remove_inds,
                    axis=0,
                )

        # need to read model/s ?
        if "read_mod" in operations:
            # insert space for new models in data array (for every network / species in memory)
            for model_to_read in models_to_read:
                models_to_read_ind = self.read_instance.data_labels.index(model_to_read)

                for networkspeci in self.read_instance.networkspecies:
                    self.read_instance.data_in_memory[networkspeci] = np.insert(
                        self.read_instance.data_in_memory[networkspeci],
                        models_to_read_ind,
                        np.full(
                            (
                                1,
                                len(
                                    self.read_instance.station_references[networkspeci]
                                ),
                                len(self.read_instance.time_array),
                            ),
                            np.nan,
                            dtype=np.float32,
                        ),
                        axis=0,
                    )


            # get list of yearmonths to read
            yearmonths_to_read = get_yearmonths_to_read(
                self.read_instance.yearmonths,
                self.read_instance.start_date,
                self.read_instance.end_date,
                self.read_instance.resolution,
            )

            # read data
            self.read_data(yearmonths_to_read, models_to_read)

        # if removing or adding models, update plotting parameters colours, zorder and model grid edges
        if ("remove_mod" in operations) or ("read_mod" in operations):
            data_labels_to_remove = [
                mod
                for mod in models_to_remove
                if mod in list(self.read_instance.plotting_params.keys())
            ]
            data_labels_to_add = [
                mod
                for mod in models_to_read
                if mod not in list(self.read_instance.plotting_params.keys())
            ]
            update_plotting_parameters(
                self.read_instance,
                data_labels_to_remove=data_labels_to_remove,
                data_labels_to_add=data_labels_to_add,
            )

        # for non-GHOST delete valid station indices variables because we do not want to
        # remove the stations with 0 valid measurements before the filter has been updated,
        # this will happen later
        if hasattr(self.read_instance, "valid_station_inds") and (
            not self.read_instance.reading_ghost
        ):
            delattr(self.read_instance, "valid_station_inds")
            delattr(self.read_instance, "valid_station_inds_temporal_colocation")

        # re-initialise and update metadata fields for read metadata
        init_metadata(self.read_instance)
        update_metadata_fields(self.read_instance)

        # if loading from a conf file then load metadata fields
        if self.read_instance.from_conf:
            metadata_conf(self.read_instance)

        # determine if have daily forecast active or not
        self.read_instance.daily_forecast = np.any(
            [
                True
                for data_label in self.read_instance.data_labels
                if "-daily" in data_label
            ]
        )

        # determine if have combined forecast active or not
        self.read_instance.combined_forecast = np.any(
            [
                True
                for data_label in self.read_instance.data_labels
                if "-combined" in data_label
            ]
        )

        # if have reading daily or combined forecast data, make original copy of data labels, models and plotting params,
        # as will be modified later and may need restoring, for dashboard mode only
        if (
            (self.read_instance.daily_forecast)
            or (self.read_instance.combined_forecast)
        ) & (self.read_instance.mode not in ["report", "library"]):
            self.read_instance.original_data_labels = copy.deepcopy(
                self.read_instance.data_labels
            )
            self.read_instance.original_data_labels_raw = copy.deepcopy(
                self.read_instance.data_labels_raw
            )
            self.read_instance.original_models = copy.deepcopy(
                self.read_instance.experiments
            )
            self.read_instance.original_plotting_params = copy.deepcopy(
                self.read_instance.plotting_params
            )

        # print basic information species
        self.read_instance.logger.info("\nOBSERVATIONS")
        for network in self.read_instance.networkspecies:
            self.read_instance.logger.info(f" - {network}")
        if self.read_instance.filter_species:
            self.read_instance.logger.info("OBSERVATIONS TO FILTER BY")
            for network_model, parameters in self.read_instance.filter_species.items():
                self.read_instance.logger.info(f" - {network_model} {parameters}")
        # print models after observations
        if self.read_instance.experiments:
            self.read_instance.logger.info("MODELS")
            mods_printed = []
            for model, alias in self.read_instance.experiments.items():
                if "-daily" in model:
                    model = replace_forecast_suffix(model, "daily")
                    alias = replace_forecast_suffix(alias, "daily")
                if "-combined" in model:
                    model = replace_forecast_suffix(model, "combined")
                    alias = replace_forecast_suffix(alias, "combined")
                # gridded models split into forecast labels are printed once, with their lead days
                if model.endswith("::gridded"):
                    model = remove_forecast_suffix(model)
                if model not in mods_printed:
                    str_model = f" - {model}"
                    # gridded models are read for the forecast days of their interpolated
                    # versions, or of their own forecast labels when not loaded interpolated.
                    # Gridded models that are not forecast experiments have no lead days
                    if model.endswith("::gridded") and is_gridded_model_forecast(self.read_instance):
                        lead_days = get_map_lead_days(self.read_instance)
                        base_data_labels = get_gridded_model_base_data_labels(self.read_instance)
                        # versions without data in the period have no forecast days,
                        # so the grid falls back to lead day 1
                        if base_data_labels and not any(
                            base_data_label in forecast_days
                            for forecast_days in self.read_instance.forecast_days_per_data_label.values()
                            for base_data_label in base_data_labels
                        ):
                            # base labels are the interpolated versions of the gridded model,
                            # or the gridded model itself when it is not loaded interpolated
                            loaded_interpolated = any(
                                (not data_label_raw.endswith("::gridded"))
                                and (get_model_id(data_label_raw) == get_model_id(model))
                                for data_label_raw in self.read_instance.data_labels_raw
                            )
                            if loaded_interpolated:
                                msg = (
                                    f"{', '.join(sorted(base_data_labels))} has no interpolated data "
                                    f"in the selected period, so the grid of {model} is drawn with lead day 1."
                                )
                            else:
                                msg = (
                                    f"{model} has no forecast data in the selected period, "
                                    "so its grid is drawn with lead day 1."
                                )
                            show_message(
                                self.read_instance, msg, from_conf=self.read_instance.from_conf
                            )
                        lead_days = [str(day) for day in lead_days]
                        if len(lead_days) > 1:
                            str_lead_days = "s {} and {}".format(", ".join(lead_days[:-1]), lead_days[-1])
                        else:
                            str_lead_days = f" {lead_days[0]}"
                        # name the forecast option the lead days come from, only if it was applied to the
                        # gridded model (it has forecast indices), otherwise lead day 1 is used by default.
                        # The option type is taken from the first forecast entry, as in update_forecast_indices
                        str_forecast = ""
                        if any(
                            indices
                            for forecast_indices in self.read_instance.forecast_indices_per_data_label.values()
                            for base_data_label, indices in forecast_indices.items()
                            if base_data_label in base_data_labels
                        ):
                            forecast_type = next(
                                fct for fct in ["day", "combined", "daily"]
                                if fct in self.read_instance.forecast[0]
                            )
                            str_forecast = f"{forecast_type} option "
                        str_model += f" ({str_forecast}with data from lead day{str_lead_days})"
                    elif self.read_instance.alias_flag:
                        str_model += f" ({alias})"
                    self.read_instance.logger.info(str_model)
                    mods_printed.append(model)

        # get data arrays for gridded model if any
        species = np.unique([networkspeci.split('|')[1]
                            for networkspeci in self.read_instance.networkspecies])
        self.read_instance.gridded_var_data = {}
        for speci in species:      
            result = self.read_gridded_data(speci)

            if result is None:
                continue

            grid_sum, grid_count, days, leads, lat, lon, files = result

            self.read_instance.gridded_var_data[speci] = {
                "sum": grid_sum,
                "count": grid_count,
                "day": days,
                "lead": leads,
                "lat": lat,
                "lon": lon,
                "files": files,
            }

        # warn if map_grid_forecast_lead_days is not used: no gridded data loaded,
        # gridded model not a forecast experiment, or some of its lead days were not loaded
        if self.read_instance.map_grid_forecast_lead_days:
            if not self.read_instance.gridded_var_data:
                msg = "'map_grid_forecast_lead_days' is set, but no gridded data is loaded, so it is not used."
                show_message(self.read_instance, msg)
            elif not is_gridded_model_forecast(self.read_instance):
                # first gridded model is the one read
                model_id = next(
                    get_model_id(data_label_raw)
                    for data_label_raw in self.read_instance.data_labels_raw
                    if data_label_raw.endswith("::gridded")
                )
                msg = (
                    f"'map_grid_forecast_lead_days' is not used because {model_id} "
                    "is not a forecast experiment."
                )
                show_message(self.read_instance, msg)
            else:
                loaded_lead_days = get_map_lead_days(self.read_instance)
                not_loaded = [
                    lead_day for lead_day in self.read_instance.map_grid_forecast_lead_days
                    if lead_day not in loaded_lead_days
                ]
                if not_loaded:
                    str_not_loaded = ", ".join(str(lead_day) for lead_day in not_loaded)
                    str_loaded = ", ".join(str(lead_day) for lead_day in loaded_lead_days)
                    if len(not_loaded) == len(self.read_instance.map_grid_forecast_lead_days):
                        consequence = "so the grid uses all loaded lead days"
                    elif len(not_loaded) == 1:
                        consequence = "so it is not used on the grid"
                    else:
                        consequence = "so they are not used on the grid"
                    if len(not_loaded) == 1:
                        str_not_loaded = f"Lead day {str_not_loaded} of 'map_grid_forecast_lead_days' was"
                    else:
                        str_not_loaded = f"Lead days {str_not_loaded} of 'map_grid_forecast_lead_days' were"
                    msg = f"{str_not_loaded} not loaded (loaded: {str_loaded}), {consequence}."
                    show_message(self.read_instance, msg)

                # in report and library modes, maps of a single forecast day (day mode) keep
                # their own lead day, so warn that the field is only used on the other maps
                # (not in the dashboard, where the grid lead days do not depend on the map).
                # The forecast type is taken from the first forecast entry, as in update_forecast_indices,
                # as daily and combined labels are still split per lead day until they are merged
                day_mode = bool(self.read_instance.forecast) and ("day" in self.read_instance.forecast[0])
                single_day_labels = [
                    data_label for data_label in self.read_instance.data_labels
                    if day_mode and (get_data_label_lead_day(self.read_instance, data_label) is not None)
                ]
                if (
                    (self.read_instance.mode in ["report", "library"])
                    and single_day_labels
                    and (len(not_loaded) < len(self.read_instance.map_grid_forecast_lead_days))
                ):
                    msg = (
                        "'map_grid_forecast_lead_days' is not used on maps of a single forecast day "
                        f"(e.g. {single_day_labels[0]}), which keep their own lead day. "
                        "It is only used on the other maps."
                    )
                    show_message(self.read_instance, msg)

    def read_basic_metadata(self):
        """
        Extracts unique basic station metadata and handles spatial colocation across multiple networkspecies (if set).
        The basic metadata fields are: station_reference, station_name, longitude, latitude, measurement_altitude,
        station_classification and area_classification.
        """

        # define dictionaries for storing basic metadata across all species to read
        self.read_instance.station_references = {}
        self.read_instance.station_names = {}
        self.read_instance.station_longitudes = {}
        self.read_instance.station_latitudes = {}
        self.read_instance.station_measurement_altitudes = {}
        self.read_instance.nonghost_units = {}
        self.read_instance.station_order_inds_invert = None

        # iterate through network, speci pairs
        for networkspeci in (
            self.read_instance.networkspecies + self.read_instance.filter_networkspecies
        ):
            # get individual network and species strings
            network = networkspeci.split("|")[0]
            speci = networkspeci.split("|")[1]

            # get file root
            # GHOST
            if self.read_instance.reading_ghost:
                file_root = "%s/%s/%s/%s/%s/%s_" % (
                    self.read_instance.ghost_root,
                    network,
                    self.read_instance.ghost_version,
                    self.read_instance.resolution,
                    speci,
                    speci,
                )
            # non-GHOST
            else:
                file_root = "%s/%s/%s/%s/%s_" % (
                    self.read_instance.nonghost_root,
                    network,
                    self.read_instance.resolution,
                    speci,
                    speci,
                )

            # get relevant files
            relevant_files_before_filter = sorted(
                [
                    file_root + str(yyyymm) + ".nc"
                    for yyyymm in self.read_instance.yearmonths
                ]
            )
            relevant_files = copy.deepcopy(relevant_files_before_filter)

            # drop files if they don't exist
            for file in relevant_files_before_filter:
                if not os.path.exists(file):
                    relevant_files.remove(file)

            # if have 0 files to read for networkspeci, then drop networkspeci
            if len(relevant_files) == 0:
                if networkspeci in self.read_instance.networkspecies:
                    self.read_instance.networkspecies.remove(networkspeci)
                    self.read_instance.species.remove(networkspeci.split("|")[1])
                    msg = "There is no available observational data for the network|species: {}. Dropping.".format(
                        networkspeci
                    )
                    show_message(self.read_instance, msg)
                elif networkspeci in self.read_instance.filter_networkspecies:
                    self.read_instance.filter_networkspecies.remove(networkspeci)
                    del self.read_instance.filter_species[networkspeci]
                    msg = "There is no available observational data for the filter network|species: {}. Dropping.".format(
                        networkspeci
                    )
                    show_message(self.read_instance, msg)
                continue

            # get basic metadata for speci

            # define arrays for storing speci metadata
            speci_station_references = []
            speci_station_names = []
            speci_station_longitudes = []
            speci_station_latitudes = []
            speci_station_measurement_altitudes = []

            # read metadata
            tuple_arguments = []
            for fname in relevant_files:
                tuple_arguments.append(
                    (fname, self.read_instance.reading_ghost, self.read_instance.logger)
                )
            returned_data = [read_netcdf_metadata(args) for args in tuple_arguments]

            # unzip returned data
            for returned_data_per_month in returned_data:
                speci_station_references = np.append(
                    speci_station_references, returned_data_per_month[0]
                )
                speci_station_longitudes = np.append(
                    speci_station_longitudes, returned_data_per_month[1]
                )
                speci_station_latitudes = np.append(
                    speci_station_latitudes, returned_data_per_month[2]
                )
                speci_station_names = np.append(
                    speci_station_names, returned_data_per_month[3]
                )
                speci_station_measurement_altitudes = np.append(
                    speci_station_measurement_altitudes, returned_data_per_month[4]
                )

            # for non-GHOST data, check if station name and measurement altitude are available in files, and
            # get list of additional variables to read that maybe available in files (must be subset of GHOST variables)
            # also get non-GHOST measurement units
            if not self.read_instance.reading_ghost:
                # define base list of non-GHOST metadata variables to read
                self.read_instance.nonghost_metadata_vars_to_read = [
                    "station_reference",
                    "longitude",
                    "latitude",
                ]
                basic_metadata_read = [
                    speci_station_references,
                    speci_station_longitudes,
                    speci_station_latitudes,
                ]

                # check if station names are available in files
                if len(speci_station_names) > 0:
                    self.read_instance.nonghost_metadata_vars_to_read.append(
                        "station_name"
                    )
                    basic_metadata_read.append(speci_station_names)
                    have_station_name = True
                else:
                    have_station_name = False

                # check if measurement altitudes are available in files
                if len(speci_station_measurement_altitudes) > 0:
                    self.read_instance.nonghost_metadata_vars_to_read.append(
                        "measurement_altitude"
                    )
                    basic_metadata_read.append(speci_station_measurement_altitudes)
                    have_measurement_altitude = True
                else:
                    have_measurement_altitude = False

                # get non-GHOST measurement units (take from first relevant file)
                ncdf_root = Dataset(relevant_files[0])
                self.read_instance.nonghost_units[networkspeci] = ncdf_root[speci].units

                # get list of nonghost variables to read (subset of full GHOST variables)
                for ghost_metadata_var in list(
                    self.read_instance.standard_metadata.keys()
                ):
                    if (ghost_metadata_var in ncdf_root.variables) & (
                        ghost_metadata_var
                        not in self.read_instance.nonghost_metadata_vars_to_read
                    ):
                        self.read_instance.nonghost_metadata_vars_to_read.append(
                            ghost_metadata_var
                        )

                # check if area classification is available in files (if not already added)
                if (
                    "area_classification"
                    not in self.read_instance.nonghost_metadata_vars_to_read
                ):
                    if "station_area" in ncdf_root.variables:
                        self.read_instance.nonghost_metadata_vars_to_read.append(
                            "area_classification"
                        )

                # check if station classification is available in files (if not already added)
                if (
                    "station_classification"
                    not in self.read_instance.nonghost_metadata_vars_to_read
                ):
                    if "station_type" in ncdf_root.variables:
                        self.read_instance.nonghost_metadata_vars_to_read.append(
                            "station_classification"
                        )

                # check if DOI (ACTRIS) is available in files (if not already added)
                if "doi" not in self.read_instance.nonghost_metadata_vars_to_read:
                    if "doi" in ncdf_root.variables:
                        self.read_instance.nonghost_metadata_vars_to_read.append("doi")

                # check if national facility (ACTRIS) is available in files (if not already added)
                if (
                    "actris_national_facility"
                    not in self.read_instance.nonghost_metadata_vars_to_read
                ):
                    if "actris_national_facility" in ncdf_root.variables:
                        self.read_instance.nonghost_metadata_vars_to_read.append(
                            "actris_national_facility"
                        )

                # close first relevant file
                ncdf_root.close()

            # for GHOST data, just set up some variables for checks
            else:
                basic_metadata_read = [
                    speci_station_references,
                    speci_station_longitudes,
                    speci_station_latitudes,
                    speci_station_names,
                    speci_station_measurement_altitudes,
                ]
                have_station_name = True
                have_measurement_altitude = True

            # double check that lengths of read variables are the same
            if len(set(map(len, basic_metadata_read))) != 1:
                error = "Error: Some metadata variables do not appear in all netCDF files. This should not be the case!"
                self.read_instance.logger.error(error)
                sys.exit(1)

            # get unique station references and apply unique indices to the other variables
            unique_station_references, station_unique_indices = np.unique(
                speci_station_references, return_index=True
            )
            self.read_instance.station_references[
                networkspeci
            ] = unique_station_references
            self.read_instance.station_longitudes[
                networkspeci
            ] = speci_station_longitudes[station_unique_indices]
            self.read_instance.station_latitudes[
                networkspeci
            ] = speci_station_latitudes[station_unique_indices]
            if have_station_name:
                self.read_instance.station_names[networkspeci] = speci_station_names[
                    station_unique_indices
                ]
            if have_measurement_altitude:
                self.read_instance.station_measurement_altitudes[
                    networkspeci
                ] = speci_station_measurement_altitudes[station_unique_indices]

        # if have more than 1 networkspecies (including filter networkspecies), and spatial_colocation is active,
        # then spatially colocate stations across species
        if (
            len(
                (
                    self.read_instance.networkspecies
                    + self.read_instance.filter_networkspecies
                )
            )
            > 1
        ) & (self.read_instance.spatial_colocation):
            # get intersecting station indices across species (handle both GHOST and non-GHOST cases)
            self.sc = SpatialColocation(self.read_instance)

            # if have zero intersecting indices after spatial colocation: the dashboard always
            # colocates spatially, as its station selection and plots take the same stations in
            # every network and species, so the read stops; otherwise deactivate spatial colocation
            if len(self.sc.intersecting_indices[self.sc.firstnetworkspeci]) == 0:
                if self.read_instance.mode == "dashboard":
                    msg = (
                        "The networks and species to read share no station, so they cannot be "
                        "shown together in the dashboard. Read them separately."
                    )
                    show_message(self.read_instance, msg)
                    self.read_instance.invalid_read = True
                    return
                msg = "spatial_colocation is set to False, as have 0 intersecting stations across species."
                show_message(self.read_instance, msg)
                self.read_instance.spatial_colocation = False
            # otherwise, iterate through networkspecies specific intersecting indices, reducing associated variables
            # for specific intersecting indices per networkspecies
            else:
                for ns, ns_intersects in self.sc.intersecting_indices.items():
                    self.read_instance.station_references[
                        ns
                    ] = self.read_instance.station_references[ns][ns_intersects]
                    self.read_instance.station_longitudes[
                        ns
                    ] = self.read_instance.station_longitudes[ns][ns_intersects]
                    self.read_instance.station_latitudes[
                        ns
                    ] = self.read_instance.station_latitudes[ns][ns_intersects]
                    if ns in self.read_instance.station_measurement_altitudes:
                        self.read_instance.station_measurement_altitudes[
                            ns
                        ] = self.read_instance.station_measurement_altitudes[ns][
                            ns_intersects
                        ]
                    if ns in self.read_instance.station_names:
                        self.read_instance.station_names[
                            ns
                        ] = self.read_instance.station_names[ns][ns_intersects]

    def check_forecast(
        self,
        yearmonths_to_read=None,
        data_labels=None,
        data_labels_raw=None,
        networkspecies=None,
        resolution=None,
        ghost_version=None,
    ):
        """
        Identifies the available forecast days for model data by inspecting NetCDF dimensions.

        Parameters
        ----------
        yearmonths_to_read : list, optional
            Target months to check; if None, it is calculated from the current instance date range.
        data_labels : list, optional
            Display labels for the data; defaults to instance data labels.
        data_labels_raw : list, optional
            Raw identifiers for the data; defaults to instance raw data labels.
        networkspecies : list, optional
            List of networkspecies pairs; defaults to instance networkspecies.
        resolution : str, optional
            The resolution for the forecast data; defaults to instance resolution.
        ghost_version : str, optional
            The GHOST version for the forecast data; defaults to instance GHOST version.
        """

        # set data labels if not defined
        if data_labels is None:
            data_labels = copy.deepcopy(self.read_instance.data_labels)

        # set data labels raw if not defined
        if data_labels_raw is None:
            data_labels_raw = copy.deepcopy(self.read_instance.data_labels_raw)

        # set networkspecies if not defined
        if networkspecies is None:
            networkspecies = copy.deepcopy(self.read_instance.networkspecies)

        # set resolution if not defined
        if resolution is None:
            resolution = copy.deepcopy(self.read_instance.resolution)

        # set ghost version if not defined
        if ghost_version is None:
            ghost_version = copy.deepcopy(self.read_instance.ghost_version)

        # set forecast_days_per_data_label to be empty dictionary
        self.read_instance.forecast_days_per_data_label = {}

        # set yearmonths_to_read if not defined
        if yearmonths_to_read is None:
            # gather currently selected variables
            start_date = self.read_instance.le_start_date.text()
            end_date = self.read_instance.le_end_date.text()
            resolution = self.read_instance.selected_resolution

            # get active frequency code
            active_frequency_code = get_frequency_code(resolution)

            # get time array
            time_array = pd.date_range(
                start=datetime.datetime(
                    int(start_date[:4]), int(start_date[4:6]), int(start_date[6:8])
                ),
                end=datetime.datetime(
                    int(end_date[:4]), int(end_date[4:6]), int(end_date[6:8])
                ),
                freq=active_frequency_code,
            )[:-1]

            # get yearmonths in data range (incomplete months are removed for monthly resolution)
            yearmonths = list(
                np.unique(
                    [
                        "{}0{}".format(dti.year, dti.month)
                        if len(str(dti.month)) == 1
                        else "{}{}".format(dti.year, dti.month)
                        for dti in time_array
                    ]
                )
            )

            # get yearmonths to read
            yearmonths_to_read = get_yearmonths_to_read(
                yearmonths, start_date, end_date, resolution
            )

        # iterate through network, speci pairs
        for networkspeci in networkspecies:
            # get individual network and species strings
            network = networkspeci.split("|")[0]
            speci = networkspeci.split("|")[1]

            # add dictionary of files to read
            files_to_read = {}

            # add dictionary for available and selected forecast days per data label for this networkspeci
            if networkspeci not in self.read_instance.forecast_days_per_data_label:
                self.read_instance.forecast_days_per_data_label[networkspeci] = {}

            # iterate through data labels
            for data_label, data_label_raw in zip(data_labels, data_labels_raw):
                # only check model data labels
                if data_label != self.read_instance.observations_data_label:
                    # split raw data label into model id and type
                    if "::" in data_label_raw:
                        # e.g. 'cams61_emep_ph2-eu-000::interpolated
                        model_id, _, model_type = data_label_raw.rpartition("::")

                        # gridded files have no forecast_day dimension, so their lead days
                        # are counted from the time axis of the first file in the period
                        if model_type == "gridded":
                            domain = model_id.rsplit("-", 2)[1]
                            file_root_key = (model_type, model_id, speci)
                            if (
                                file_root_key
                                not in self.read_instance.available_model_data_file_roots
                            ):
                                continue
                            try:
                                available_timesteps = self.read_instance.available_model_data[
                                    model_type
                                ][domain][resolution][speci][model_id]
                            except KeyError:
                                continue

                            # get files inside the months to read
                            yearmonths_to_read_str = {str(yyyymm) for yyyymm in yearmonths_to_read}
                            timesteps_to_read_intersect = sorted(
                                ts for ts in available_timesteps
                                if ts[:6] in yearmonths_to_read_str
                            )

                            # take the first file that exists, as missing files are only
                            # reported when reading (in read_gridded_data)
                            file_root = self.read_instance.available_model_data_file_roots[
                                file_root_key
                            ]
                            first_timestep = next(
                                (
                                    ts for ts in timesteps_to_read_intersect
                                    if os.path.exists(file_root.format(date=ts))
                                ),
                                None,
                            )
                            if first_timestep is None:
                                continue

                            files_to_read[data_label] = (
                                file_root.format(date=first_timestep),
                                first_timestep,
                            )
                            continue
                    # if nothing is saved next to ::, assume it is interpolated
                    else:
                        model_id, model_type = data_label_raw, "interpolated"

                    data_key = network
                    file_root_key = (model_type, model_id, network, speci)

                    # get file path
                    if (
                        file_root_key
                        not in self.read_instance.available_model_data_file_roots
                    ):
                        continue
                    file_root = self.read_instance.available_model_data_file_roots[
                        file_root_key
                    ]

                    try:
                        available_yearmonths = self.read_instance.available_model_data[
                            model_type
                        ][data_key][resolution][speci][model_id]
                    except KeyError:
                        continue

                    # get intersection of yearmonths_to_read and available_yearmonths
                    yearmonths_to_read_intersect = list(
                        set(yearmonths_to_read) & set(available_yearmonths)
                    )

                    # no files inside the date range, nothing to check
                    if len(yearmonths_to_read_intersect) == 0:
                        continue

                    # interpolated files have no timestep, their lead days are in the forecast dimension.
                    # Take the first file that exists
                    first_file = next(
                        (
                            relevant_file
                            for relevant_file in sorted(
                                file_root + str(yyyymm) + ".nc"
                                for yyyymm in yearmonths_to_read_intersect
                            )
                            if os.path.exists(relevant_file)
                        ),
                        None,
                    )
                    if first_file is None:
                        continue
                    files_to_read[data_label] = (first_file, None)

            # read forecast dimension for each model
            if len(files_to_read) == 0:
                continue
            else:
                returned_data = []
                for files in files_to_read.values():
                    # files that cannot be opened (e.g. corrupted) are taken as having no
                    # forecast data, so that they do not stop the mode
                    try:
                        returned_data.append(check_forecast_dimension((*files, resolution)))
                    except OSError as error:
                        # in the dashboard this only fills the models menu, nothing is being read yet
                        msg = f"Cannot check forecast days, the file cannot be opened: {error}"
                        show_message(
                            self.read_instance,
                            msg,
                            deactivate=self.read_instance.mode == "dashboard",
                        )
                        returned_data.append(0)

            # unzip returned data
            n_forecast_days = np.array(returned_data, dtype=np.int32)

            # set n forecast days for each data label
            for data_label, n_forecast_day in zip(
                list(files_to_read.keys()), n_forecast_days
            ):
                # set n forecast days per data label
                self.read_instance.forecast_days_per_data_label[networkspeci][
                    data_label
                ] = n_forecast_day

    def update_forecast_indices(
        self,
        data_labels=None,
        data_labels_raw=None,
        selected_data_labels=None,
        selected_data_labels_raw=None,
        networkspecies=None,
        init=False,
        show_warnings=False,
    ):
        """
        Updates forecast-related indices, labels, and model configurations based on current settings and selections.

        Parameters
        ----------
        data_labels : list, optional
            Display labels for the data; defaults to instance data labels.
        data_labels_raw : list, optional
            Raw identifiers for the data; defaults to instance raw data labels.
        selected_data_labels : list, optional
            Subset of display labels currently selected; defaults to all data labels.
        selected_data_labels_raw : list, optional
            Subset of raw identifiers currently selected; defaults to all raw labels.
        networkspecies : list, optional
            List of networkspecies pairs; defaults to instance networkspecies.
        init : bool, optional
            Flag indicating if this is an initialisation call to reset menu structures.
        show_warnings : bool, optional
            Warn about the selected forecast days a selected model does not have, only
            when reading (not when updating the models menu), by default False.

        Returns
        -------
        new_data_labels : list
            Updated list of data labels including generated forecast suffixes.
        new_data_labels_raw : list
            Updated list of raw data labels including generated forecast suffixes.
        new_models : dict
            Mapping of updated raw data labels to their display counterparts.
        """

        # set data labels if not defined
        if data_labels is None:
            data_labels = copy.deepcopy(self.read_instance.data_labels)

        # set selected data labels if not defined
        if selected_data_labels is None:
            selected_data_labels = copy.deepcopy(data_labels)

        # set data labels raw if not defined
        if data_labels_raw is None:
            data_labels_raw = copy.deepcopy(self.read_instance.data_labels_raw)

        # set selected data labels raw if not defined
        if selected_data_labels_raw is None:
            selected_data_labels_raw = copy.deepcopy(data_labels_raw)

        # set networkspecies if not defined
        if networkspecies is None:
            networkspecies = copy.deepcopy(self.read_instance.networkspecies)

        # list to store the forecast days that will be processed
        wanted_forecast_days = []
        if len(self.read_instance.forecast) > 0:
            for fct_ii, fct in enumerate(self.read_instance.forecast):
                # on first pass get forecast_type (e.g., 'day', 'daily', 'combined')
                if fct_ii == 0:
                    if "day" in fct:
                        forecast_type = "day"
                    elif "combined" in fct:
                        forecast_type = "combined"
                    elif "daily" in fct:
                        forecast_type = "daily"

                # remove forecast_type from forecast variable (e.g., "day3" -> "3")
                fct = fct.split(forecast_type)[-1]
                # if no forecast day then set forecast type (e.g., just "day")
                if fct == "":
                    wanted_forecast_days.append(forecast_type)
                # if colon present, get a range of forecast days (e.g., "1:5")
                elif ":" in fct:
                    colon_split = fct.split(":")
                    start_fct_day = int(colon_split[0])
                    end_fct_day = int(colon_split[1]) + 1
                    # do not allow forecast day to start before 1
                    if start_fct_day < 1:
                        start_fct_day = 1
                    # create array of days (e.g., [1,2,3,4,5])
                    fct_days = np.arange(start_fct_day, end_fct_day, dtype=np.int32)
                    for fct_day in fct_days:
                        wanted_forecast_days.append(fct_day)
                # else it’s a single forecast day (e.g., "3")
                else:
                    wanted_forecast_days.append(int(fct))

        # initialise dictionary to store forecast indices per data label
        self.read_instance.forecast_indices_per_data_label = {}

        # prepare unique lists to track which labels are added/removed across network species
        unique_data_labels_to_add = []
        unique_data_labels_raw_to_add = []
        unique_data_labels_to_remove = []
        unique_data_labels_raw_to_remove = []

        # reset models pop-up menu options if in dashboard mode, and are initialising
        # (done once for all networkspecies, otherwise models only available for some
        # networkspecies lose their entry when a later networkspeci resets the menu)
        if (self.read_instance.mode not in ["report", "library"]) & (init):
            self.read_instance.models_menu["models"]["forecast"] = {}
            self.read_instance.models_menu["models"]["forecast_days"] = {}
        # otherwise reset selected and disabled forecast variable and day options 
        # (to ensure data labels that are no longer selected are cleaned)
        elif (self.read_instance.mode not in ["report", "library"]) & (not init):
            for data_label in self.read_instance.models_menu["models"]["forecast"]:
                self.read_instance.models_menu["models"]["forecast"][data_label][
                    1
                ] = []
                self.read_instance.models_menu["models"]["forecast"][data_label][
                    2
                ] = []
                self.read_instance.models_menu["models"]["forecast_days"][
                    data_label
                ][1] = []

        # models loaded interpolated, as their gridded versions are read for the forecast
        # days of the interpolated versions, so are not split into forecast labels
        interpolated_model_ids = {
            get_model_id(data_label_raw)
            for data_label_raw in selected_data_labels_raw
            if (data_label_raw != self.read_instance.observations_data_label)
            and (not data_label_raw.endswith("::gridded"))
        }

        # forecast options set in the model field are applied to all models, so throw error if
        # models with forecast data have different ones (models without forecast data are skipped),
        # only when reading from a configuration file, as dashboard selections are checked when reading
        forecast_per_model = getattr(self.read_instance, "forecast_per_model", {})
        if (self.read_instance.mode in ["report", "library"] or self.read_instance.from_conf) and any(
            fct is not None for fcts in forecast_per_model.values() for fct in fcts
        ):
            forecasts_per_forecast_model = {}
            for networkspeci in networkspecies:
                for data_label, data_label_raw in zip(data_labels, data_labels_raw):
                    if data_label == self.read_instance.observations_data_label:
                        continue
                    # gridded models loaded interpolated follow their interpolated versions
                    if data_label_raw.endswith("::gridded") and (
                        get_model_id(data_label_raw) in interpolated_model_ids
                    ):
                        continue
                    if self.read_instance.forecast_days_per_data_label[networkspeci].get(data_label, 0) == 0:
                        continue
                    forecasts_per_forecast_model[get_model_id(data_label_raw)] = frozenset(
                        forecast_per_model.get(get_model_id(data_label_raw), {None})
                    )
            if len(set(forecasts_per_forecast_model.values())) > 1:
                options = ", ".join(
                    "{}: {}".format(model, ", ".join(sorted(fct if fct else "none" for fct in fcts)))
                    for model, fcts in forecasts_per_forecast_model.items()
                )
                error = f"Error: Models with forecast data have different forecast options in the model name ({options}). "
                error += "Forecast options are applied to all models, so they must be the same for all models with "
                error += "forecast data, or be set in the 'forecast' field."
                self.read_instance.logger.error(error)
                sys.exit(1)

        # iterate over each network species
        for networkspeci in networkspecies:
            # temporary lists for each species
            data_labels_to_remove = []
            data_labels_raw_to_remove = []
            data_labels_to_add = []
            data_labels_raw_to_add = []

            # initialise dictionary for this network species
            self.read_instance.forecast_indices_per_data_label[networkspeci] = {}
            for data_label, data_label_raw in zip(data_labels, data_labels_raw):
                # skip the observation data label
                if data_label == self.read_instance.observations_data_label:
                    continue
                self.read_instance.forecast_indices_per_data_label[networkspeci][
                    data_label
                ] = {}
                # if do not have forecast days for data label, data does not exist for data label, so continue
                if (
                    data_label
                    not in self.read_instance.forecast_days_per_data_label[networkspeci]
                ):
                    continue
                # gridded models loaded interpolated follow the forecast days of their interpolated versions
                gridded_follows_interpolated = data_label_raw.endswith("::gridded") and (
                    get_model_id(data_label_raw) in interpolated_model_ids
                )
                # get number of forecast days for this label
                n_forecast_days = self.read_instance.forecast_days_per_data_label[
                    networkspeci
                ][data_label]

                # reset models pop-up menu options if in dashboard mode for specific data label (as now know will reset it)
                if self.read_instance.mode not in ["report", "library"]:
                    if (
                        data_label
                        in self.read_instance.models_menu["models"]["forecast"]
                    ):
                        del self.read_instance.models_menu["models"]["forecast"][
                            data_label
                        ]
                        del self.read_instance.models_menu["models"]["forecast_days"][
                            data_label
                        ]

                # if no forecast days available, just update the menu with empty entry
                if n_forecast_days == 0:
                    self.update_forecast_menu(
                        networkspeci, data_label, "", n_forecast_days, ""
                    )
                else:
                    # if no specific forecast requested, or gridded model follows its
                    # interpolated versions, still update empty menu entry
                    if (len(wanted_forecast_days) == 0) or gridded_follows_interpolated:
                        self.update_forecast_menu(
                            networkspeci, data_label, "", n_forecast_days, ""
                        )
                    else:
                        # a gridded model loaded alone has no station data to merge per lead day,
                        # so with daily and combined it is not split into forecast labels: its
                        # forecast labels are only mapped to their indices below, which is where
                        # its lead days are read from (get_map_lead_days). With day, each lead day
                        # gets its own label, to be selected for the map
                        split_data_label = not (
                            data_label_raw.endswith("::gridded")
                            and (forecast_type in ["daily", "combined"])
                        )

                        # mark the data label for removal if it was selected (will be replaced by forecast versions)
                        if (data_label in selected_data_labels) and split_data_label:
                            data_labels_to_remove.append(data_label)
                            data_labels_raw_to_remove.append(data_label_raw)

                        # if forecast type covers all days (combined/daily/day)
                        if wanted_forecast_days[0] in ["combined", "daily", "day"]:
                            for wanted_forecast_index in range(n_forecast_days):
                                # create new label names with forecast day index
                                new_data_label = add_forecast_suffix(
                                    data_label,
                                    "{}{}".format(forecast_type, wanted_forecast_index + 1),
                                )
                                new_data_label_raw = add_forecast_suffix(
                                    data_label_raw,
                                    "{}{}".format(forecast_type, wanted_forecast_index + 1),
                                )
                                # map new labels to forecast indices
                                self.read_instance.forecast_indices_per_data_label[
                                    networkspeci
                                ][data_label][new_data_label] = wanted_forecast_index
                                # update the forecast menu with the new labels
                                self.update_forecast_menu(
                                    networkspeci,
                                    data_label,
                                    new_data_label,
                                    n_forecast_days,
                                    wanted_forecast_days[0],
                                )
                                # if label was selected, add the new one to be displayed
                                if (data_label in selected_data_labels) and split_data_label:
                                    data_labels_to_add.append(new_data_label)
                                    data_labels_raw_to_add.append(new_data_label_raw)

                        else:
                            # warn about the wanted forecast days the model does not have
                            missing_forecast_days = [
                                str(wanted_forecast_day)
                                for wanted_forecast_day in wanted_forecast_days
                                if wanted_forecast_day > n_forecast_days
                            ]
                            if show_warnings and missing_forecast_days and (
                                data_label in selected_data_labels
                            ):
                                if len(missing_forecast_days) == len(wanted_forecast_days):
                                    msg = (
                                        f"{data_label} has {n_forecast_days} lead day(s) for "
                                        f"{networkspeci}, none of the selected forecast days "
                                        f"({', '.join(missing_forecast_days)})."
                                    )
                                else:
                                    msg = (
                                        f"{data_label} has {n_forecast_days} lead day(s) for "
                                        f"{networkspeci}, so forecast day(s) "
                                        f"{', '.join(missing_forecast_days)} cannot be loaded for it."
                                    )
                                show_message(self.read_instance, msg)

                            # otherwise, handle explicit list of wanted forecast days
                            for wanted_forecast_day in wanted_forecast_days:
                                if wanted_forecast_day <= n_forecast_days:
                                    # create new forecast label for that specific day
                                    new_data_label = add_forecast_suffix(
                                        data_label,
                                        "{}{}".format(forecast_type, wanted_forecast_day),
                                    )
                                    new_data_label_raw = add_forecast_suffix(
                                        data_label_raw,
                                        "{}{}".format(forecast_type, wanted_forecast_day),
                                    )
                                    # store forecast index (zero-based)
                                    self.read_instance.forecast_indices_per_data_label[
                                        networkspeci
                                    ][data_label][new_data_label] = (
                                        wanted_forecast_day - 1
                                    )
                                    # update forecast menu
                                    self.update_forecast_menu(
                                        networkspeci,
                                        data_label,
                                        new_data_label,
                                        n_forecast_days,
                                        wanted_forecast_day,
                                    )
                                    # if label was selected, add new label to lists
                                    if (data_label in selected_data_labels) and split_data_label:
                                        data_labels_to_add.append(new_data_label)
                                        data_labels_raw_to_add.append(
                                            new_data_label_raw
                                        )

            # ensure unique tracking of labels to add/remove across all species
            for data_label_to_remove in data_labels_to_remove:
                if data_label_to_remove not in unique_data_labels_to_remove:
                    unique_data_labels_to_remove.append(data_label_to_remove)
            for data_label_raw_to_remove in data_labels_raw_to_remove:
                if data_label_raw_to_remove not in unique_data_labels_raw_to_remove:
                    unique_data_labels_raw_to_remove.append(data_label_raw_to_remove)
            for data_label_to_add in data_labels_to_add:
                if data_label_to_add not in unique_data_labels_to_add:
                    unique_data_labels_to_add.append(data_label_to_add)
            for data_label_raw_to_add in data_labels_raw_to_add:
                if data_label_raw_to_add not in unique_data_labels_raw_to_add:
                    unique_data_labels_raw_to_add.append(data_label_raw_to_add)

        # update data labels and models (replace removed labels with new forecasted ones)
        if (len(unique_data_labels_to_remove) > 0) & (
            len(unique_data_labels_to_add) > 0
        ):
            new_data_labels = []
            new_data_labels_raw = []
            new_models = {}

            # iterate through selected data labels and build updated lists
            for data_label, data_label_raw in zip(
                selected_data_labels, selected_data_labels_raw
            ):
                # keep original labels if not removed
                if data_label not in unique_data_labels_to_remove:
                    new_data_labels.append(data_label)
                    new_data_labels_raw.append(data_label_raw)
                    if data_label != self.read_instance.observations_data_label:
                        new_models[data_label_raw] = data_label
                else:
                    # replace removed labels with corresponding forecast labels
                    for data_label_to_add, data_label_raw_to_add in zip(
                        unique_data_labels_to_add, unique_data_labels_raw_to_add
                    ):
                        # find base label before forecast suffix
                        base_data_label_to_add = remove_forecast_suffix(data_label_to_add)
                        if base_data_label_to_add == data_label:
                            new_data_labels.append(data_label_to_add)
                            new_data_labels_raw.append(data_label_raw_to_add)
                            new_models[data_label_raw_to_add] = data_label_to_add
        else:
            # if no changes were made, keep existing selections
            new_data_labels = copy.deepcopy(selected_data_labels)
            new_data_labels_raw = copy.deepcopy(selected_data_labels_raw)
            new_models = {}
            for data_label, data_label_raw in zip(new_data_labels, new_data_labels_raw):
                if data_label != self.read_instance.observations_data_label:
                    new_models[data_label_raw] = data_label

        # return updated data label lists and model mapping
        return new_data_labels, new_data_labels_raw, new_models

    def update_forecast_menu(
        self,
        networkspeci,
        data_label,
        new_data_label,
        n_forecast_days,
        wanted_forecast_day,
    ):
        """
        Update the forecast menu options and selection states for the dashboard interface.

        Parameters
        ----------
        networkspeci : str
            The specific networkspecies string being processed.
        data_label : str
            The original display label of the model dataset.
        new_data_label : str
            The newly generated label containing the forecast suffix.
        n_forecast_days : int
            Total number of forecast days available in the dataset.
        wanted_forecast_day : str or int
            The specific forecast day or type requested (e.g., 'combined', 'daily', or an integer).
        """

        # Only proceed if are in dashboard mode
        if self.read_instance.mode not in ["report", "library"]:
            # Case 1: No forecast days are available
            if n_forecast_days == 0:
                # Initialise all forecast-related lists as empty
                available_forecast_vars = []
                available_forecast_day_vars = []
                selected_forecast_vars = []
                selected_forecast_day_var = ""
                disabled_forecast_vars = []

            else:
                # Case 2: Forecast days exist → build available options

                # Types of forecast data that can be selected
                available_forecast_vars = ["combined", "daily", "day"]

                # List all available forecast day labels (e.g. 'day 1', 'day 2', ...)
                available_forecast_day_vars = [
                    "day {}".format(forecast_day + 1)
                    for forecast_day in range(n_forecast_days)
                ]

                # If no specific forecast day is requested
                if wanted_forecast_day == "":
                    selected_forecast_vars = []
                    selected_forecast_day_var = ""
                    disabled_forecast_vars = []

                else:
                    # Extract the forecast type from the new data label (e.g., '-combined', '-daily', '-day...')
                    forecast_extension = new_data_label.split("-")[-1]

                    # Determine which forecast variable is selected and which others should be disabled
                    if "combined" in forecast_extension:
                        selected_forecast_vars = ["combined"]
                        disabled_forecast_vars = ["daily", "day"]
                    elif "daily" in forecast_extension:
                        selected_forecast_vars = ["daily"]
                        disabled_forecast_vars = ["combined", "day"]
                    elif "day" in forecast_extension:
                        selected_forecast_vars = ["day"]
                        disabled_forecast_vars = ["combined", "daily"]

                    # Get the index of the selected forecast day from a mapping of forecast indices
                    selected_forecast_index = (
                        self.read_instance.forecast_indices_per_data_label[
                            networkspeci
                        ][data_label][new_data_label]
                    )

                    # Convert index to a display label (e.g. index 0 → 'day 1')
                    selected_forecast_day_var = "day {}".format(
                        selected_forecast_index + 1
                    )

            # If this data_label has no existing entry in the forecast menu, initialize it
            if data_label not in self.read_instance.models_menu["models"]["forecast"]:
                # Store available, selected, and disabled forecast variable options
                self.read_instance.models_menu["models"]["forecast"][data_label] = [
                    available_forecast_vars,
                    selected_forecast_vars,
                    disabled_forecast_vars,
                ]

                # Initialise available forecast day options and empty selected list
                self.read_instance.models_menu["models"]["forecast_days"][
                    data_label
                ] = [available_forecast_day_vars, []]

            # If a specific forecast day is selected, add it to the selected forecast days list
            if selected_forecast_day_var != "":
                self.read_instance.models_menu["models"]["forecast_days"][data_label][
                    1
                ].append(selected_forecast_day_var)

    def read_data(self, yearmonths_to_read, data_labels):
        """
        Manages the parallel reading of observational and model NetCDF data into shared memory arrays.

        Parameters
        ----------
        yearmonths_to_read : list
            List of year-month strings (YYYYMM) identifying the files to be read.
        data_labels : list
            List of data labels representing the datasets to be loaded into memory.
        """

        # create dictionary for saving files to read
        self.read_instance.files_to_read = {}

        # set argument fields to pass to read function
        tuple_argument_fields = [
            "filename",
            "station_references",
            "station_names",
            "speci",
            "observations_data_label",
            "data_label",
            "data_labels",
            "reading_ghost",
            "ghost_data_vars_to_read",
            "metadata_dtype",
            "metadata_vars_to_read",
            "logger",
            "default_qa_active",
            "filter_read",
            "network",
            "forecast_indices",
        ]
        tuple_arguments = []

        # iterate through networkspecies + filter_networkspecies
        for networkspeci in (
            self.read_instance.networkspecies + self.read_instance.filter_networkspecies
        ):
            # determine if filter networkspecies or not
            if networkspeci in self.read_instance.filter_networkspecies:
                filter_read = True
            else:
                filter_read = False

            # get individual network and species strings
            network = networkspeci.split("|")[0]
            speci = networkspeci.split("|")[1]

            # add dictionary of files to read per network-speci
            self.read_instance.files_to_read[networkspeci] = {}

            # iterate through data labels
            for data_label in data_labels:
                # get raw data label (non-alias)
                data_label_raw = self.read_instance.data_labels_raw[
                    self.read_instance.data_labels.index(data_label)
                ]

                # get base data label and data label raw (i.e. without -dayN or -daily or -combined suffix for forecast data)
                base_data_label = remove_forecast_suffix(data_label)
                base_data_label_raw = remove_forecast_suffix(data_label_raw)

                # if already have base data label in files_to_read, then continue
                if base_data_label in self.read_instance.files_to_read[networkspeci]:
                    continue

                # get species matrix
                matrix = self.read_instance.parameter_dictionary[speci]["matrix"]

                # get relevant file start dates
                # observations
                if data_label == self.read_instance.observations_data_label:
                    # GHOST
                    if self.read_instance.reading_ghost:
                        file_root = "%s/%s/%s/%s/%s/%s_" % (
                            self.read_instance.ghost_root,
                            network,
                            self.read_instance.ghost_version,
                            self.read_instance.resolution,
                            speci,
                            speci,
                        )
                        try:
                            available_yearmonths = (
                                self.read_instance.available_observation_data[network][
                                    self.read_instance.resolution
                                ][matrix][speci]
                            )
                        except KeyError:
                            continue

                    # non-GHOST
                    else:
                        file_root = "%s/%s/%s/%s/%s_" % (
                            self.read_instance.nonghost_root,
                            network,
                            self.read_instance.resolution,
                            speci,
                            speci,
                        )
                        try:
                            available_yearmonths = (
                                self.read_instance.available_observation_data[network][
                                    self.read_instance.resolution
                                ][matrix][speci]
                            )
                        except KeyError:
                            continue

                # models
                else:
                    # if are reading filter species continue to next data_label
                    if filter_read:
                        continue

                    else:
                        # split raw data label into model id and type
                        if "::" in base_data_label_raw:
                            # e.g. 'cams61_emep_ph2-eu-000::interpolated
                            model_id, _, model_type = base_data_label_raw.rpartition("::")

                            # gridded data has no stations, so it is not
                            # read here, it is read per date when the gridded map is drawn
                            if model_type == "gridded":
                                continue
                        # if nothing is saved next to ::, assume it is interpolated
                        else:
                            model_id, model_type = base_data_label_raw, "interpolated"

                        data_key = network
                        file_root_key = (model_type, model_id, network, speci)

                        # get file path
                        if (
                            file_root_key
                            not in self.read_instance.available_model_data_file_roots
                        ):
                            continue
                        file_root = self.read_instance.available_model_data_file_roots[
                            file_root_key
                        ]

                        try:
                            available_yearmonths = (
                                self.read_instance.available_model_data[model_type][data_key][
                                    self.read_instance.resolution
                                ][speci][model_id]
                            )
                        except KeyError:
                            continue

                # get intersection of yearmonths_to_read and available_yearmonths
                yearmonths_to_read_intersect = list(
                    set(yearmonths_to_read) & set(available_yearmonths)
                )
                self.read_instance.files_to_read[networkspeci][
                    base_data_label
                ] = sorted(
                    [
                        file_root + str(yyyymm) + ".nc"
                        for yyyymm in yearmonths_to_read_intersect
                    ]
                )

            # if active qa == default qa, no need to screen by QA, so inform reading function of this
            default_qa = get_default_qa(self.read_instance, speci)
            if self.read_instance.qa_per_species[speci] == default_qa:
                default_qa_active = True
            else:
                default_qa_active = False

            # iterate and read species data in all relevant netCDF files (either in serial/parallel)

            # iterate through base data labels
            for base_data_label in self.read_instance.files_to_read[networkspeci]:
                # set forecast indices
                # no forecast indices if loading observations
                if base_data_label == self.read_instance.observations_data_label:
                    forecast_indices = np.array([], dtype=np.int32)
                # no forecast indices if loading non-forecast model
                elif (
                    len(
                        self.read_instance.forecast_indices_per_data_label[
                            networkspeci
                        ][base_data_label]
                    )
                    == 0
                ):
                    forecast_indices = np.array([], dtype=np.int32)
                # get forecast indices if loading forecast model
                else:
                    forecast_indices = np.array(
                        [
                            self.read_instance.forecast_indices_per_data_label[
                                networkspeci
                            ][base_data_label][data_label]
                            for data_label in data_labels
                            if data_label
                            in self.read_instance.forecast_indices_per_data_label[
                                networkspeci
                            ][base_data_label]
                        ],
                        dtype=np.int32,
                    )

                for fname in self.read_instance.files_to_read[networkspeci][
                    base_data_label
                ]:
                    tuple_arguments.append(
                        (
                            fname,
                            self.read_instance.station_references[networkspeci],
                            self.read_instance.station_names[networkspeci],
                            speci,
                            self.read_instance.observations_data_label,
                            base_data_label,
                            self.read_instance.data_labels,
                            self.read_instance.reading_ghost,
                            self.read_instance.ghost_data_vars_to_read,
                            self.read_instance.metadata_dtype,
                            self.read_instance.metadata_vars_to_read,
                            self.read_instance.logger,
                            default_qa_active,
                            filter_read,
                            network,
                            forecast_indices,
                        )
                    )

        # get n read workers
        n_workers = self.choose_n_read_workers(tuple_arguments)

        # read data
        if n_workers > 1:
            self.read_parallel(
                tuple_arguments, tuple_argument_fields, data_labels, n_workers
            )
        else:
            self.read_serial(tuple_arguments)

        # get data arrays for final validation checks
        for networkspeci in (
            self.read_instance.networkspecies + self.read_instance.filter_networkspecies
        ):
            # determine if filter networkspecies or not
            if networkspeci in self.read_instance.filter_networkspecies:
                filter_read = True
            else:
                filter_read = False

            if not filter_read:
                data_array = self.read_instance.data_in_memory[networkspeci]
            else:
                data_array = self.read_instance.filter_data_in_memory[networkspeci]

            # check if read data array consist of arrays full of -9999.0 or nan values or if they are empty
            if (data_array.size == 0) or (
                np.isin(data_array.flatten(), [-9999.0, np.nan]).all()
            ):
                if data_array.size == 0:
                    error = "Error: The observation and model arrays for {} are empty.".format(
                        networkspeci
                    )

                elif np.isin(data_array.flatten(), [-9999.0, np.nan]).all():
                    error = "Error: All observation and model arrays for {} are void.".format(
                        networkspeci
                    )

                self.read_instance.logger.error(error)
                sys.exit(1)

    def choose_n_read_workers(self, tuple_arguments):
        """
        Choose the number of workers to use for NetCDF reading.

        Based on empirical timing results, the current multiprocessing read path is
        slower than serial reading for short, medium, and longer monthly reads.
        The function therefore defaults to serial reading. This avoids process
        startup, object serialization, memory duplication, and NetCDF/HDF5 I/O
        contention overhead.

        Parameters
        ----------
        tuple_arguments : list
            List of per-file read argument tuples that would be passed to the
            NetCDF read function.

        Returns
        -------
        n_workers : int
            Number of read workers to use. A value of 1 means serial reading.
        """

        return 1

    def read_serial(self, tuple_arguments):
        """
        Reads observational and/or model NetCDF data sequentially.

        This method iterates through the provided list of per-file argument tuples
        and calls the NetCDF read function for each file in serial (single-process)
        mode. It is typically used for smaller workloads where the overhead of
        multiprocessing outweighs any potential performance benefit.

        Each tuple in ``tuple_arguments`` contains all required inputs for reading
        a single NetCDF file, and is passed directly to
        ``self.read_netcdf_data``. The returned results for each file are collected
        into a list, preserving the original order of the input arguments.

        Compared to ``read_parallel``, this method avoids process creation,
        inter-process communication, and shared-memory overhead, which can lead to
        better performance for small to medium-sized reads.

        Parameters
        ----------
        tuple_arguments : list
            List of argument tuples passed to the NetCDF read function. Each tuple
            contains the information required to read one file, such as filename,
            station references, species name, data label, and other read options.
        """

        [self.read_netcdf_data(args) for args in tuple_arguments]

    def read_parallel(
        self, tuple_arguments, tuple_argument_fields, data_labels, n_workers
    ):
        """
        Reads observational and/or model NetCDF data in parallel using shared memory arrays.

        This method coordinates multiprocessing-based reading for each active
        network/species pair. For every network/species combination, it creates
        shared memory arrays for the main data, optional GHOST auxiliary variables,
        timestamps, QA flags, and data-provider flags. Worker processes read the
        relevant NetCDF files into these shared arrays, after which the parent
        process copies the completed shared arrays back into the main
        ``read_instance`` memory structures.

        Filter species are handled separately from normal read species. For filter
        species, only the filter-data array is shared and updated. For non-filter
        species, the method updates the main data array, monthly metadata array,
        and, when applicable, GHOST auxiliary data arrays.

        Parameters
        ----------
        tuple_arguments : list
            List of argument tuples passed to the NetCDF worker read function.
            Each tuple contains the information needed to read one file, including
            filename, station metadata, species name, data label, forecast indices,
            and other read options. The position of each value in the tuple is
            described by ``tuple_argument_fields``.

        tuple_argument_fields : list
            List of field names describing the order of values in each tuple in
            ``tuple_arguments``. This is used to extract fields such as
            ``'filename'``, ``'network'``, ``'speci'``, and ``'data_label'`` when
            filtering arguments by network/species and when assigning returned
            metadata to the correct year-month slot.

        data_labels : list
            List of active data labels to read. For non-filter species, the shared
            data array is created with one leading dimension per data label. For
            filter species, only a single data layer is used because filter species
            are read only as observational filter arrays.

        n_workers : int
            Number of worker processes to use in the multiprocessing pool. Each
            worker reads one or more NetCDF files and writes numerical data into
            shared memory arrays initialised by this method.
        """

        # create arrays to share across processes (for parallel multiprocessing use)
        # this only works for numerical dtypes, i.e. not strings
        timestamp_array_shared = multiprocessing.RawArray(
            ctypes.c_int64, len(self.read_instance.timestamp_array)
        )
        if (
            self.read_instance.reading_ghost
            or self.read_instance.network[0] == "actris/actris"
        ) & (self.read_instance.observations_data_label in data_labels):
            flags_shared = multiprocessing.RawArray(
                ctypes.c_uint8, len(self.read_instance.flags)
            )
        else:
            flags_shared = None
        # fill arrays
        timestamp_array_shared[:] = self.read_instance.timestamp_array
        if (
            self.read_instance.reading_ghost
            or self.read_instance.network[0] == "actris/actris"
        ) & (self.read_instance.observations_data_label in data_labels):
            flags_shared[:] = self.read_instance.flags

        # iterate through networkspecies + filter_networkspecies
        for networkspeci in (
            self.read_instance.networkspecies + self.read_instance.filter_networkspecies
        ):
            # determine if filter networkspecies or not
            if networkspeci in self.read_instance.filter_networkspecies:
                filter_read = True
            else:
                filter_read = False

            # get individual network and species strings
            speci = networkspeci.split("|")[1]

            # get tuple arguments specific for networkspeci
            network_index = tuple_argument_fields.index("network")
            speci_index = tuple_argument_fields.index("speci")
            specific_tuple_arguments = [
                arg
                for arg in tuple_arguments
                if "{}|{}".format(arg[network_index], arg[speci_index]) == networkspeci
            ]

            # create network/speci specific arrays to share across processes (for parallel multiprocessing use)
            # this only works for numerical dtypes, i.e. not strings
            if not filter_read:
                data_in_memory_shared_shape = (
                    len(data_labels),
                    len(self.read_instance.station_references[networkspeci]),
                    len(self.read_instance.time_array),
                )
            else:
                data_in_memory_shared_shape = (
                    1,
                    len(self.read_instance.station_references[networkspeci]),
                    len(self.read_instance.time_array),
                )
            data_in_memory_shared = multiprocessing.RawArray(
                ctypes.c_float,
                data_in_memory_shared_shape[0]
                * data_in_memory_shared_shape[1]
                * data_in_memory_shared_shape[2],
            )
            if (
                self.read_instance.reading_ghost
                or self.read_instance.network[0] == "actris/actris"
            ) & (self.read_instance.observations_data_label in data_labels):
                qa_shared = multiprocessing.RawArray(
                    ctypes.c_uint8, len(self.read_instance.qa_per_species[speci])
                )
                if not filter_read:
                    ghost_data_in_memory_shared_shape = (
                        len(self.read_instance.ghost_data_vars_to_read),
                        len(self.read_instance.station_references[networkspeci]),
                        len(self.read_instance.time_array),
                    )
                    ghost_data_in_memory_shared = multiprocessing.RawArray(
                        ctypes.c_float,
                        ghost_data_in_memory_shared_shape[0]
                        * ghost_data_in_memory_shared_shape[1]
                        * ghost_data_in_memory_shared_shape[2],
                    )
                else:
                    ghost_data_in_memory_shared_shape = None
                    ghost_data_in_memory_shared = None
            else:
                qa_shared = None
                ghost_data_in_memory_shared_shape = None
                ghost_data_in_memory_shared = None

            # wrap data_in_memory_shared and ghost_data_in_memory_shared as numpy arrays so we can easily manipulate the data.
            data_in_memory_shared_np = np.frombuffer(
                data_in_memory_shared, dtype=np.float32
            ).reshape(data_in_memory_shared_shape)
            if (
                (self.read_instance.reading_ghost)
                & (self.read_instance.observations_data_label in data_labels)
                & (not filter_read)
            ):
                ghost_data_in_memory_shared_np = np.frombuffer(
                    ghost_data_in_memory_shared, dtype=np.float32
                ).reshape(ghost_data_in_memory_shared_shape)

            # fill arrays
            if not filter_read:
                data_label_indices = [
                    self.read_instance.data_labels.index(data_label)
                    for data_label in data_labels
                ]
                np.copyto(
                    data_in_memory_shared_np,
                    self.read_instance.data_in_memory[networkspeci][
                        data_label_indices, :, :
                    ],
                )
            else:
                np.copyto(
                    data_in_memory_shared_np,
                    self.read_instance.filter_data_in_memory[networkspeci][:, :],
                )

            if (
                self.read_instance.reading_ghost
                or self.read_instance.network[0] == "actris/actris"
            ) & (self.read_instance.observations_data_label in data_labels):
                qa_shared[:] = self.read_instance.qa_per_species[speci]
                if self.read_instance.reading_ghost:
                    if not filter_read:
                        np.copyto(
                            ghost_data_in_memory_shared_np,
                            self.read_instance.ghost_data_in_memory[networkspeci],
                        )

            # iterate and read species data in all relevant netCDF files (either in serial/parallel)

            # read data in parallel
            # setup pool of N workers on N CPUs
            pool = multiprocessing.Pool(
                n_workers,
                initializer=init_shared_vars_read_netcdf_data,
                initargs=(
                    data_in_memory_shared,
                    data_in_memory_shared_shape,
                    ghost_data_in_memory_shared,
                    ghost_data_in_memory_shared_shape,
                    timestamp_array_shared,
                    qa_shared,
                    flags_shared,
                ),
            )
            returned_data = pool.map(read_netcdf_data, specific_tuple_arguments)

            # wait for worker processes to terminate before continuing
            pool.close()
            pool.join()

            # finalise assignment of data
            # non-filter data
            if not filter_read:
                # iterate through read file data and place metadata into full array as appropriate
                for returned_data_ii, returned_data_per_month in enumerate(
                    returned_data
                ):
                    returned_filename = specific_tuple_arguments[returned_data_ii][
                        tuple_argument_fields.index("filename")
                    ]
                    returned_data_label = specific_tuple_arguments[returned_data_ii][
                        tuple_argument_fields.index("data_label")
                    ]
                    returned_yearmonth = returned_filename.split("_")[-1][:6]
                    if (
                        returned_data_label
                        == self.read_instance.observations_data_label
                    ):
                        # if returned_data_per_month is empty list, do not add
                        if len(returned_data_per_month) > 0:
                            self.read_instance.metadata_in_memory[networkspeci][
                                :,
                                self.read_instance.yearmonths.index(returned_yearmonth),
                            ] = returned_data_per_month[:, 0]

                # save to data in memory
                self.read_instance.data_in_memory[networkspeci][
                    data_label_indices, :, :
                ] = data_in_memory_shared_np
                if (self.read_instance.reading_ghost) & (
                    self.read_instance.observations_data_label in data_labels
                ):
                    self.read_instance.ghost_data_in_memory[
                        networkspeci
                    ] = ghost_data_in_memory_shared_np

            # filter data
            else:
                # save to filter data in memory
                self.read_instance.filter_data_in_memory[networkspeci][
                    :, :
                ] = data_in_memory_shared_np

    def read_netcdf_data(self, tuple_arguments):
        """
        Handles the reading and filtering of observational or model netCDF data.

        Parameters
        ----------
        tuple_arguments : tuple
            A collection of arguments including file paths, station references, species names,
            shared memory handles, and quality control settings.

        Returns
        -------
        boolean
            Returns boolean indicating if read was successful.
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

        # define networkspeci
        networkspeci = "{}|{}".format(network, speci)

        # get yearmonth index
        file_yearmonth = relevant_file.split("_")[-1][:6]
        yearmonth_index = self.read_instance.yearmonths.index(file_yearmonth)

        # get active data array in memory
        if filter_read:
            data_in_memory = self.read_instance.filter_data_in_memory[networkspeci]
            data_in_memory = data_in_memory[np.newaxis, :]
        else:
            data_in_memory = self.read_instance.data_in_memory[networkspeci]

        # read netCDF frame
        ncdf_root = Dataset(relevant_file, mode="r")

        # get file time as integer timestamp
        time_var = ncdf_root.variables["time"]
        file_timestamp = time_var_to_asi8(time_var)

        # get valid file time indices (i.e. those times in active full time array)
        valid_file_time_indices = np.where(
            np.logical_and(
                file_timestamp >= self.read_instance.timestamp_array[0],
                file_timestamp <= self.read_instance.timestamp_array[-1],
            )
        )[0]

        # get indices relative to active full timestamp array
        full_array_time_indices = np.searchsorted(
            self.read_instance.timestamp_array, file_timestamp[valid_file_time_indices]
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
                error = (
                    "Error: {} cannot be read because it has no station_name.".format(
                        relevant_file
                    )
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
        current_file_station_indices = non_nan_original_indices[
            matched_filtered_indices
        ]

        # for all unique station references that are contained within file station references array
        # get the index of the station reference in the unique station references array
        station_to_index = {ref: i for i, ref in enumerate(station_references)}
        valid_refs = refs_non_nan[matched_filtered_indices]
        full_array_station_indices = np.fromiter(
            (station_to_index[r] for r in valid_refs),
            dtype=np.int32,
            count=len(valid_refs),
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
                sorted_station_names,
                file_station_references[current_file_station_indices],
            )
            full_array_station_indices = np.take(index, sorted_index, mode="clip")

        # if still have zero current_file_station_indices in all unique station references (can happen due to station colocation)
        # then return from function without reading
        if len(current_file_station_indices) == 0:
            return False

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
                    species_data = ncdf_root[speci][fsi:lsi, valid_file_time_indices]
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
                    species_data = ncdf_root[speci][fsi:lsi, valid_file_time_indices]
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
                        self.read_instance.ghost_data_in_memory[networkspeci][
                            ghost_data_var_ii,
                            full_array_station_indices[:, np.newaxis],
                            full_array_time_indices[np.newaxis, :],
                        ] = ghost_data

            if (reading_ghost) or (network == "actris/actris"):
                # if some qa flags selected then screen observations
                if read_qa:
                    if len(self.read_instance.qa_per_species[speci]) > 0:
                        # screen out observations which are associated with any of the selected qa flags
                        qa_data = ncdf_root["qa"][fsi:lsi, valid_file_time_indices, :]
                        qa_data = qa_data[current_file_station_indices_adjusted]
                        species_data[
                            np.isin(
                                qa_data, self.read_instance.qa_per_species[speci]
                            ).any(axis=2)
                        ] = np.nan

                # if some data provider flags selected then screen observations
                if len(self.read_instance.flags) > 0:
                    # screen out observations which are associated with any of the selected data provider flags
                    flag_data = ncdf_root["flag"][fsi:lsi, valid_file_time_indices, :]
                    flag_data = flag_data[current_file_station_indices_adjusted]
                    species_data[
                        np.isin(flag_data, self.read_instance.flags).any(axis=2)
                    ] = np.nan

            # write filtered species data to shared file data
            data_in_memory[
                data_labels.index(observations_data_label),
                full_array_station_indices[:, np.newaxis],
                full_array_time_indices[np.newaxis, :],
            ] = species_data

            # get file metadata
            if not filter_read:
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
                                        ["".join(val) for val in meta_val]
                                    )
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
                    self.read_instance.metadata_in_memory[networkspeci][meta_var][
                        full_array_station_indices, yearmonth_index
                    ] = meta_val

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
                    relevant_data = ncdf_root[speci][fsi:lsi, valid_file_time_indices]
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

        return True

    def read_model_dataset(self, ds, speci, units, standard_parameter_speci, time_indices, 
                           first_file=True):
        """
        Read model dataset

        Parameters
        ----------
        ds : netCDF4.Dataset
            Opened model gridded dataset
        speci : str
            Speci
        units : str
            Units to convert the model data to
        standard_parameter_speci : dict
            GHOST standard parameters dictionary
        time_indices : np.ndarray
            Sorted indices of the timesteps to read from the file
        first_file : bool, optional
            Indicates if dataset to read comes from first file in files_to_read list, by default True

        Returns
        -------
        np.array
            Gridded model variable data of the selected timesteps
        np.array
            Gridded model latitude for first file
        np.array
            Gridded model longitude for first file
        """

        speci_object = ds[speci]

        # drop level
        if len(speci_object.shape) == 4:
            z_varname = speci_object.dimensions[1]

            # check if species Z dimension is named correctly, and in correct BSC standard order
            # if not, model grid won't be plotted
            # Z dimension is valid if == 'z' or 'lev' or 'alt' or 'height' or 'level'
            if z_varname not in ["lev", "z", "alt", "height", "level"]:
                msg = f"Z dimension incorrectly named in {ds.filepath()}. Z={z_varname}. Model grid won't be plotted."
                show_message(self.read_instance, msg)
                return None, None, None

            # check if vertical dimension goes up or down to get correct index for surface
            mod_vert_obj = ds[z_varname]
            direction = mod_vert_obj.positive

            # if direction == 'up', surface index is location of mininum value in z var
            if direction == "up":
                z_index = np.argmin(mod_vert_obj[:])
            # if direction == 'down', surface index is location of maximum value in z var
            elif direction == "down":
                z_index = np.argmax(mod_vert_obj[:])
            # if cannot determine a surface index, model grid won't be plotted
            else:
                msg = f"Cannot determine surface index in vertical dimension in {ds.filepath()}. Z={z_varname}. Model grid won't be plotted."
                show_message(self.read_instance, msg)
                return None, None, None

            read_data = speci_object[time_indices, z_index, :, :]
        else:
            read_data = speci_object[time_indices]

        # convert model units to the wanted units
        mod_speci_units = speci_object.units
        conversion_factor = get_conversion_factor(
            mod_speci_units, units, standard_parameter_speci
        )
        read_data = read_data * conversion_factor

        # replace masked values (fill values) by NaN, as the mask is lost when writing
        # into the preallocated (non-masked) array in read_gridded_data
        read_data = np.ma.filled(read_data, np.nan)

        lat, lon = None, None
        if first_file:
            # get lat, lon and units from first readable file
            for name in ("lat", "latitude"):
                if name in ds.variables:
                    lat = ds.variables[name][:]
                    break
            else:
                msg = "Latitudes cannot be read, model grid won't be plotted."
                show_message(self.read_instance, msg)
                return None, None, None
            for name in ("lon", "longitude"):
                if name in ds.variables:
                    lon = ds.variables[name][:]
                    break
            else:
                msg = "Longitudes cannot be read, model grid won't be plotted."
                show_message(self.read_instance, msg)
                return None, None, None
        
        return read_data, lat, lon

    def read_gridded_data(self, speci):
        """
        Read model gridded data

        Parameters
        ----------
        speci : str
            Current speci (e.g. sconco3)

        Returns
        -------
        np.array
            Sum of gridded model variable data per day and lead day, with shape
            (day, lead, lat, lon)
        np.array
            Number of valid (non-NaN) values added to each sum, with the same shape
        np.array
            datetime64 start of each day of the day dimension
        np.array
            Lead day of the lead dimension (1 = first 24 hours after the model
            initialisation), 0 for files that are not forecast runs: the lead days
            that can be read, so a slice is empty (count 0) when no file has its lead day
        np.array
            Gridded model latitude
        np.array
            Gridded model longitude
        list
            (filepath, time indices, timestamps, lead days) of the timesteps read from
            each file, to read them again on the fly in read_gridded_timesteps
        """

        # get lead days
        lead_days = get_map_lead_days(self.read_instance)

        # get gridded model loaded
        # model id without forecast suffix, as gridded models loaded alone are split into forecast labels
        selected_gridded_models = [
            get_model_id(data_label_raw)
            for data_label_raw in self.read_instance.data_labels_raw
            if data_label_raw.endswith("::gridded")
        ]

        # nothing to draw if no gridded model is selected
        if len(selected_gridded_models) == 0:
            return None
        
        # use first lead day by default
        if lead_days is None:
            lead_days = [1]

        # take the first selected gridded model
        model_id = selected_gridded_models[0]
        domain = model_id.rsplit("-", 2)[1]
        resolution = self.read_instance.resolution

        file_root_key = ("gridded", model_id, speci)

        # get file path
        if (
            file_root_key
            not in self.read_instance.available_model_data_file_roots
        ):
            return None
        file_root = self.read_instance.available_model_data_file_roots[
            file_root_key
        ]

        try:
            available_timesteps = self.read_instance.available_model_data[
                "gridded"
            ][domain][resolution][speci][model_id]
        except KeyError:
            return None

        # get start (inclusive) and end (exclusive) of all loaded period at first
        start = self.read_instance.time_array[0]
        end = self.read_instance.time_array[-1] + pd.tseries.frequencies.to_offset(
            self.read_instance.active_frequency_code
        )
        
        # keep only files that can have data inside the period
        timesteps_to_read_intersect = [
            ts
            for ts in available_timesteps
            if model_file_overlaps_period(ts, start, end, lead_days)
        ]

        # no files inside the date range, nothing to check
        if len(timesteps_to_read_intersect) == 0:
            return None

        # keep the grid in the standard units of the species, as networks of the species can
        # have their data in other units: it is converted to them when the map draws it
        standard_parameter_speci = self.read_instance.parameter_dictionary[speci]
        standard_units = standard_parameter_speci["standard_units"]

        # get start of first day of the period, to get the day of each timestep
        first_day = start.floor("D")
        day_length = pd.Timedelta(days=1).value

        # get start of each day covered by the period (end is exclusive)
        n_days = int(np.ceil((end - first_day) / pd.Timedelta(days=1)))
        days = first_day.to_datetime64() + np.arange(n_days) * np.timedelta64(1, "D")

        # get lead days that can be read, known from the file names before opening any
        # file, so the sums and counts per day and lead day can be allocated once and
        # filled while reading: forecast runs keep only timesteps of the wanted lead days
        # (see get_forecast_run_mask), and files that are not forecast runs have lead day 0.
        # A wanted lead day that no file has keeps an empty slice (count 0), which adds
        # nothing to the statistics and is reported below as missing data
        is_forecast_run_file = [len(timestep) == 10 for timestep in timesteps_to_read_intersect]
        leads = set(lead_days) if any(is_forecast_run_file) else set()
        if not all(is_forecast_run_file):
            leads.add(0)
        leads = np.array(sorted(leads))

        # read each file once: its times first, to get the day and lead day of each
        # timestep, then its data, added to the sums and counts of that day and lead day
        grid_sum, grid_count = None, None
        lat, lon = None, None
        files = []
        for timestep in sorted(timesteps_to_read_intersect):
            # skip files not found, the days they cover are reported as days without data
            filepath = file_root.format(date=timestep)
            if not os.path.exists(filepath):
                continue

            with Dataset(filepath) as ds:
                # get timesteps of file inside period
                file_timestamps = time_var_to_asi8(ds["time"])
                in_period = (file_timestamps >= start.value) & (file_timestamps < end.value)
                
                # forecast runs: keep only timesteps of wanted lead days
                is_forecast_run = len(timestep) == 10
                if is_forecast_run:
                    run_start = pd.to_datetime(timestep, format="%Y%m%d%H")
                    in_period &= get_forecast_run_mask(
                        file_timestamps,
                        run_start,
                        lead_days,
                    )

                # skip file if there are no timesteps to use
                if not in_period.any():
                    continue

                # get indices of timesteps to read (inside period and, for forecast runs, of wanted lead days)
                time_indices = np.flatnonzero(in_period)

                # get lead day of each timestep read, or 0 if file is not a forecast run.
                # As in get_forecast_run_mask, lead day N covers [run start + (N-1) days, run start + N days)
                selected_timestamps = file_timestamps[time_indices]
                if is_forecast_run:
                    file_lead_days = (
                        (selected_timestamps - run_start.value) // pd.Timedelta(days=1).value + 1
                    )
                else:
                    file_lead_days = np.zeros(selected_timestamps.shape, dtype=np.int64)

                timestep_data, file_lat, file_lon = self.read_model_dataset(
                    ds,
                    speci,
                    standard_units,
                    standard_parameter_speci,
                    time_indices,
                    first_file=False if lat is not None else True
                )

            # stop reading if data could not be read, as files of the same model share structure
            if timestep_data is None:
                return None

            if lat is None:
                lat, lon = file_lat, file_lon

            # create sum and count arrays for all days and lead days, taking grid shape
            # and dtype from first file read. A day has at most 24 hourly values per
            # lead day, so the count fits in uint8
            if grid_sum is None:
                shape = (n_days, len(leads)) + timestep_data.shape[1:]
                grid_sum = np.zeros(shape, dtype=timestep_data.dtype)
                grid_count = np.zeros(shape, dtype=np.uint8)

            # get day and position of lead day in leads of each timestep
            day_indices = (selected_timestamps - first_day.value) // day_length
            lead_indices = np.searchsorted(leads, file_lead_days)

            # add the timesteps of each (day, lead day) cell to its sum and count.
            # NaN values (fill values) add nothing to the sum or to the count
            for day_index, lead_index in set(zip(day_indices, lead_indices)):
                in_cell = (day_indices == day_index) & (lead_indices == lead_index)
                cell_data = timestep_data[in_cell]
                grid_sum[day_index, lead_index] += np.nansum(cell_data, axis=0)
                grid_count[day_index, lead_index] += np.sum(~np.isnan(cell_data), axis=0, dtype=np.uint8)

            files.append((filepath, time_indices, selected_timestamps, file_lead_days))

            # free data of this file before reading the next one, so the data of
            # two files is never in memory at the same time
            del timestep_data, cell_data

        # nothing read if no file found has timesteps to use
        if grid_sum is None:
            return None

        # warn if some days of the period have no valid gridded data (e.g. forecast runs
        # not found), as they are not drawn on the grid. Forecast runs are checked per
        # wanted lead day (a lead day no file has is an empty slice), and files that are
        # not forecast runs (lead 0) as a whole
        has_data = grid_count.reshape(n_days, len(leads), -1).any(axis=2)
        checked_lead_days = [0] if leads.tolist() == [0] else lead_days
        some_data_missing = not has_data[:, np.isin(leads, checked_lead_days)].all()
        if some_data_missing:
            msg = (
                f"Some gridded data of {model_id} ({speci}) is missing in the selected period, "
                "so it is not drawn on the grid for those days."
            )
            show_message(self.read_instance, msg)

        return grid_sum, grid_count, days, leads, lat, lon, files

    def read_gridded_timesteps(self, speci, start, end, lead_days=None):
        """
        Read on the fly the gridded model timesteps inside a period, from the files
        found in read_gridded_data, without keeping them in memory

        Parameters
        ----------
        speci : str
            Current speci (e.g. sconco3)
        start : pd.Timestamp
            Start of period (inclusive)
        end : pd.Timestamp
            End of period (exclusive)
        lead_days : list of int, optional
            Lead days to read (plus files that are not forecast runs), by default None
            (all loaded lead days)

        Returns
        -------
        np.array or None
            Sum of gridded model variable data of the timesteps, with shape (lat, lon)
        np.array or None
            Number of valid (non-NaN) values added to the sum, with the same shape
        """

        gridded_data = self.read_instance.gridded_var_data.get(speci)
        if gridded_data is None:
            return None, None

        # keep the grid in the standard units of the species, as networks of the species can
        # have their data in other units: it is converted to them when the map draws it
        standard_parameter_speci = self.read_instance.parameter_dictionary[speci]
        standard_units = standard_parameter_speci["standard_units"]

        grid_sum, grid_count = None, None
        for filepath, time_indices, timestamps, file_lead_days in gridded_data["files"]:
            # get timesteps of file inside period and of wanted lead day
            wanted = (timestamps >= start.value) & (timestamps < end.value)
            if lead_days is not None:
                wanted &= np.isin(file_lead_days, lead_days) | (file_lead_days == 0)
            if not wanted.any():
                continue

            with Dataset(filepath) as ds:
                timestep_data, _, _ = self.read_model_dataset(
                    ds,
                    speci,
                    standard_units,
                    standard_parameter_speci,
                    time_indices[wanted],
                    first_file=False
                )

            # stop reading if data could not be read, as files of the same model share structure
            if timestep_data is None:
                return None, None

            # NaN values (fill values) add nothing to the sum or to the count
            file_sum = np.nansum(timestep_data, axis=0, dtype=np.float64)
            file_count = np.sum(~np.isnan(timestep_data), axis=0, dtype=np.int64)
            if grid_sum is None:
                grid_sum, grid_count = file_sum, file_count
            else:
                grid_sum += file_sum
                grid_count += file_count

        return grid_sum, grid_count