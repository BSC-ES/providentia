""" Class for Providentia library mode """

import copy
import datetime
import os
import random
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import cartopy.crs as ccrs
import yaml
import warnings

from providentia.auxiliar import CURRENT_PATH, join, expand_plot_characteristics, Tee, correct_plot_type_name
from .configuration import get_subsection_opts, load_conf
from .configuration import ProvConfiguration
from .dashboard.fields_menus import (
    init_metadata,
    init_period,
    init_coverage,
    metadata_conf,
    update_metadata_fields,
    update_period_fields,
    update_coverage_fields,
    period_conf,
    coverage_conf,
)
from .filter import DataFilter
from .plotting.engines.plotly.plotting import PlottingPlotly
from .plotting.engines.matplotlib.plotting import PlottingMatplotlib
from .plotting.plot_aux import download_plot_data_to_csv
from .read import DataReader
from .read_aux import (
    generate_file_trees,
    get_possible_resampling_resolutions,
    get_periodic_nonrelevant_temporal_resolutions,
    get_periodic_relevant_temporal_resolutions,
    get_grid_title,
    get_map_grid_forecast_lead_days,
    get_valid_models,
    get_valid_obs_files_in_date_range,
)
from .statistics import (
    calculate_statistic,
    generate_colourbar,
    generate_colourbar_detail,
    get_gridded_statistic,
    get_selected_station_count,
    get_selected_station_data,
    get_z_statistic_info,
)
from .warnings_prv import show_message
from .writing import export_configuration, export_data_npz, export_netcdf


PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
fairmode_settings = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings/fairmode.yaml"))
)

# do not print deprecated warnings
warnings.filterwarnings("ignore")

# determine if using jupyter notebook or not
try:
    __IPYTHON__
    jupyter_session = True
except NameError:
    jupyter_session = False


class Providentia:
    """Class for Providentia Library mode"""

    def __init__(self, config="", engine="matplotlib", **kwargs):
        """
        Initialize the library mode environment

        Parameters
        ----------
        config : str, optional
            Path to the configuration file. If not given, the configuration is
            taken from the passed arguments and the defaults.
        engine : str, optional
            Library that draws the plots, 'matplotlib' (default) or 'plotly'.
        **kwargs : dict
            Optional command-line arguments that override default configuration values.
        """

        # set config to self
        self.config = config

        # set kwargs to self
        self.kwargs = kwargs

        # make configuration file visible to other modes
        self.kwargs["config"] = config

        # update kwargs to detect library mode
        self.kwargs["library"] = True

        # load statistical yamls
        self.basic_stats = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/basic_stats.yaml"))
        )
        self.modbias_stats = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/model_bias_stats.yaml"))
        )

        # load coverage information
        self.coverage_info = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/internal/coverage.yaml"))
        )

        # set configuration variables, as well as any other defined variables
        self.valid_config = self.set_config(**self.kwargs)

        # return if no valid configuration file
        if not self.valid_config:
            return

        # initialise DataReader class
        self.datareader = DataReader(self)

        # library that draws the plots, matplotlib or plotly
        self.engine = engine

        # check for self defined plot characteristics file
        # plot characteristics of the tests, or of the library, with the block of the engine
        if self.tests:
            mode = "tests"
        else:
            mode = "library"
        if self.plot_characteristics_filename == "":
            self.plot_characteristics_filename = join(
                PROVIDENTIA_ROOT, "settings/plot_characteristics.yaml"
            )
        plot_characteristics = yaml.safe_load(open(self.plot_characteristics_filename))
        self.plot_characteristics_templates = expand_plot_characteristics(
            plot_characteristics, mode, engine=self.engine
        )

        # initialise Plotting class of the engine (PlottingMatplotlib draws with matplotlib,
        # PlottingPlotly with plotly)
        if self.engine == "matplotlib":
            self.plotting = PlottingMatplotlib(read_instance=self, canvas_instance=self)
        elif self.engine == "plotly":
            self.plotting = PlottingPlotly(read_instance=self, canvas_instance=self)
        else:
            self.logger.error(f"Engine {self.engine} is not available")
            self.valid_config = False
            return

        # add general plot characteristics to self
        for k, val in self.plot_characteristics_templates["general"].items():
            if k not in kwargs:
                setattr(self, k, val)

        # set some key configuration variables
        self.periodic_relevant_temporal_resolutions = (
            get_periodic_relevant_temporal_resolutions(self.resolution)
        )
        self.periodic_nonrelevant_temporal_resolutions = (
            get_periodic_nonrelevant_temporal_resolutions(self.resolution)
        )
        self.data_labels = [self.observations_data_label] + list(
            self.experiments.values()
        )
        self.data_labels_raw = [self.observations_data_label] + list(
            self.experiments.keys()
        )
        self.networkspecies = [
            "{}|{}".format(network, speci)
            for network, speci in zip(self.network, self.species)
        ]

        # show warning to load data
        self.warning_to_load = True

        self.plot_elements = {}
        self.plot_elements["data_labels_active"] = self.data_labels

    def read(self):
        """Wrapper method to read data."""

        self.logger.info("Reading data")

        # the selected stations are indices of the stations read before
        if hasattr(self, "relative_selected_station_inds"):
            del self.relative_selected_station_inds

        # read data
        self.datareader.read_setup(["reset"])

    def apply_filter(self):
        """Method to apply filters to data."""

        self.logger.info("Filtering data")

        # filter data
        DataFilter(self)

        # get selected station data
        get_selected_station_data(
            read_instance=self, canvas_instance=self, networkspecies=self.networkspecies
        )

    def filter(self, field, limit=None, keep=None, remove=None, lower=None, upper=None):
        """
        Wrapper method to filter data.

        Parameters
        ----------
        field : str
            Field to filter by.
        limit : str, optional
            Limit for filtering coverage fields.
        keep : str or list of str, optional
            Data to keep.
        remove : str or list of str, optional
            Data to remove.
        lower : str, optional
            Lower bound to retain data.
        upper : str, optional
            Upper bound to retain data.
        """

        if not self.have_valid_state(data=True):
            return

        # variable to know if to filter or not
        do_filter = False

        # make sure keep and remove arguments are lists
        if keep is not None:
            if type(keep) is str:
                keep = [keep]
        if remove is not None:
            if type(remove) is str:
                remove = [remove]

        # field is a coverage field?
        if (field in self.coverage_menu["rangeboxes"]["map_vars"]) or (
            field in self.coverage_menu["rangeboxes"]["map_vars_old"]
        ):
            do_filter = True

            if field in self.coverage_menu["rangeboxes"]["map_vars"]:
                field_index = self.coverage_menu["rangeboxes"]["map_vars"].index(field)
            elif field in self.coverage_menu["rangeboxes"]["map_vars_old"]:
                field_index = self.coverage_menu["rangeboxes"]["map_vars_old"].index(
                    field
                )

            # ensure limit is set for field
            if limit is not None:
                self.coverage_menu["rangeboxes"]["current_lower"][field_index] = limit
            else:
                msg = "When filtering by coverage field: {}, 'limit' must be passed as an argument.".format(
                    field
                )
                show_message(self, msg)
                return

        # field is a period field?
        elif field == "period":
            do_filter = True

            # if neither keep or remove are defined, filtering cannot be done
            if (keep is None) and (remove is None):
                msg = "When filtering by a period field, 'keep' or 'remove' must be passed as arguments."
                show_message(self, msg)
                return

            if keep is not None:
                new_keep = copy.deepcopy(
                    self.period_menu["checkboxes"]["keep_selected"]
                )
                for item in keep:
                    if item not in new_keep:
                        new_keep.append(item)
                self.period_menu["checkboxes"]["keep_selected"] = new_keep
            if remove is not None:
                new_remove = copy.deepcopy(
                    self.period_menu["checkboxes"]["remove_selected"]
                )
                for item in remove:
                    if item not in new_remove:
                        new_remove.append(item)
                self.period_menu["checkboxes"]["remove_selected"] = new_remove

        # field is bounds?
        elif field == 'bounds':
            # if neither lower or upper are defined, filtering cannot be done
            if (lower is None) and (upper is None):
                msg = "When filtering by a numeric metadata field, 'lower' or 'upper' must be passed as arguments."
                show_message(self, msg)
                return
                    
            do_filter = True
            if lower is not None:
                self.lower_bound = {
                    networkspeci: np.float32(lower)
                    for networkspeci in self.networkspecies
                }
            if upper is not None:
                self.upper_bound = {
                    networkspeci: np.float32(upper)
                    for networkspeci in self.networkspecies
                }
        
        # fields is a metadata field?
        else:
            for menu_type in self.metadata_types:
                if field in self.metadata_menu[menu_type]["rangeboxes"]["labels"]:
                    do_filter = True

                    # if neither lower or upper are defined, filtering cannot be done
                    if (lower is None) and (upper is None):
                        msg = "When filtering by a numeric metadata field, 'lower' or 'upper' must be passed as arguments."
                        show_message(self, msg)
                        return

                    field_index = self.metadata_menu[menu_type]["rangeboxes"][
                        "labels"
                    ].index(field)
                    if lower is not None:
                        self.metadata_menu[menu_type]["rangeboxes"]["current_lower"][
                            field_index
                        ] = lower
                    if upper is not None:
                        self.metadata_menu[menu_type]["rangeboxes"]["current_upper"][
                            field_index
                        ] = upper
                    if (
                        field
                        not in self.metadata_menu[menu_type]["rangeboxes"][
                            "apply_selected"
                        ]
                    ):
                        self.metadata_menu[menu_type]["rangeboxes"][
                            "apply_selected"
                        ].append(field)
                    break

                elif (
                    field
                    in self.metadata_menu[menu_type]["navigation_buttons"]["labels"]
                ):
                    do_filter = True

                    # if neither keep or remove are defined, filtering cannot be done
                    if (keep is None) and (remove is None):
                        msg = "When filtering by a text period field, 'keep' or 'remove' must be passed as arguments."
                        show_message(self, msg)
                        return

                    if keep is not None:
                        new_keep = copy.deepcopy(
                            self.metadata_menu[menu_type][field]["checkboxes"][
                                "keep_selected"
                            ]
                        )
                        for item in keep:
                            if item not in new_keep:
                                new_keep.append(item)
                        self.metadata_menu[menu_type][field]["checkboxes"][
                            "keep_selected"
                        ] = new_keep
                    if remove is not None:
                        new_remove = copy.deepcopy(
                            self.metadata_menu[menu_type][field]["checkboxes"][
                                "remove_selected"
                            ]
                        )
                        for item in remove:
                            if item not in new_remove:
                                new_remove.append(item)
                        self.metadata_menu[menu_type][field]["checkboxes"][
                            "remove_selected"
                        ] = new_remove
                    break

        # do filtering?
        if do_filter:
            self.apply_filter()
        # otherwise set warning that field was not found
        else:
            msg = "{} not available for filtering.".format(field)
            show_message(self, msg)

    def filter_station(self, station):
        """
        Wrapper method to filter specific station/s.

        Parameters
        ----------
        station : str
            Station reference
        """

        if not self.have_valid_state(data=True):
            return

        if type(station) is str:
            stations_to_keep = [station]
        else:
            stations_to_keep = station
        self.metadata_menu["STATION MISCELLANEOUS"]["station_reference"]["checkboxes"][
            "keep_selected"
        ] = stations_to_keep

        # filter for station/s
        self.apply_filter()

    def select_stations(self, stations=None):
        """
        Select stations without filtering, as clicking them on the map of the dashboard:
        the plots and statistics, except the map, use only them, also after filtering,
        until a new read or until select_stations is called with no stations, which
        selects every station again.

        Parameters
        ----------
        stations : list of int, optional
            Indices of the stations among the stations read (the order of
            station_references), by default None (every station)
        """

        if not self.have_valid_state(data=True):
            return

        if stations is None:
            if hasattr(self, "relative_selected_station_inds"):
                del self.relative_selected_station_inds
        else:
            stations = np.unique(np.asarray(stations, dtype=np.int32))
            n_stations = min(
                len(self.station_references[networkspeci])
                for networkspeci in self.networkspecies
            )
            if (len(stations) == 0) or (stations[0] < 0) or (stations[-1] >= n_stations):
                show_message(
                    self,
                    "Stations to select must be indices of the stations read, "
                    "from 0 to {}.".format(n_stations - 1),
                )
                return
            self.relative_selected_station_inds = stations

        get_selected_station_data(
            read_instance=self, canvas_instance=self, networkspecies=self.networkspecies
        )

    def reset(self, initialise=False):
        """
        Wrapper method to reset filter data.

        Parameters
        ----------
        initialise : bool, optional
            Indicates whether to reset data to initial state when class was initialised
        """

        if not self.have_valid_state(data=True):
            return

        if initialise:
            self.logger.info(
                f"Resetting data filters to when class was initialised, loading {self.subsection} subsection filters."
            )
        else:
            self.logger.info("Resetting all data filters.")

        # initialise structures to store fields
        init_coverage(self)
        init_period(self)
        init_metadata(self)

        # update available fields
        update_coverage_fields(self)
        update_period_fields(self)

        # for non-GHOST delete valid station indices variables because we do not want to
        # remove the stations with 0 valid measurements before the filter has been updated,
        # this will happen later
        if hasattr(self, "valid_station_inds") and (not self.reading_ghost):
            delattr(self, "valid_station_inds")
            delattr(self, "valid_station_inds_temporal_colocation")

        update_metadata_fields(self)

        # apply set fields at initalisation for filtering
        if initialise:
            coverage_conf(self)
            period_conf(self)
            metadata_conf(self)

        # re-filter
        self.apply_filter()

        # for non-GHOST, we call update_metadata_fields after filtering to remove the stations that have
        # 0 valid measurements, to do this we need to have valid_station_inds, which is obtained
        # after filtering
        if not self.reading_ghost:
            if self.station_cap:
                update_metadata_fields(self, cap=True)
            else:
                update_metadata_fields(self)

        # set variable to know if data is in intial state or not
        if initialise:
            self.initialised = True
        else:
            self.initialised = False

    def set_temporal_colocation(self, temporal_colocation):
        """
        Activate or deactivate temporal colocation, as the Temporal checkbox of the
        dashboard: the metadata fields are updated with it, and the selected data when
        colocation changes it, without filtering again.

        Parameters
        ----------
        temporal_colocation : bool
            Whether observations and models are temporally colocated
        """

        if not self.have_valid_state(data=True):
            return

        self.temporal_colocation = temporal_colocation

        if temporal_colocation and any(
            data_label_raw.endswith("::gridded") for data_label_raw in self.data_labels_raw
        ):
            show_message(self, "Temporal colocation is not applied to gridded data.")

        # the valid stations of the metadata fields depend on temporal colocation
        if self.station_cap:
            update_metadata_fields(self, cap=True)
        else:
            update_metadata_fields(self)

        # the filter computes the colocation of every station whatever this value, so only
        # the selected data needs to be computed again, and only when there are
        # observations and models to colocate
        if len(self.data_labels) >= 2:
            get_selected_station_data(
                read_instance=self, canvas_instance=self, networkspecies=self.networkspecies
            )

    def plot(
        self,
        plot,
        data_labels=None,
        labela="",
        labelb="",
        title=None,
        xlabel=None,
        ylabel=None,
        cb=True,
        legend=True,
        set_obs_legend=True,
        map_extent=None,
        annotate=False,
        bias=False,
        domain=False,
        hidedata=False,
        logx=False,
        logy=False,
        multispecies=False,
        regression=False,
        smooth=False,
        threshold=False,
        gerrity=False,
        normalise=False,
        perstation=False,
        plot_options=None,
        save=False,
        return_plot=False,
        format=None,
        width=None,
        height=None,
        networkspeci=None,
        save_data=False,
        save_data_path="saved_data",
        projection=None,
    ):
        """
        Wrapper method to make a Providentia plot.

        Parameters
        ----------
        plot : str
            Plot type.
        data_labels : list of str, optional
            Data arrays to plot, defaults to None.
        labela : str, optional
            Label of first dataset, defaults to ''.
        labelb : str, optional
            Label of second dataset (if defined then a bias plot is made), defaults to ''.
        title : str, optional
            Axes title, defaults to None.
        xlabel : str, optional
            Label on x axes, defaults to None.
        ylabel : str, optional
            Label on y axes, defaults to None.
        cb : bool, optional
            Indicates if colorbar appears on plot, defaults to True.
        legend : bool, optional
            Indicates if legend appears on plot, defaults to True.
        set_obs_legend : bool, optional
            Indicates if observations appear on legend, defaults to True.
        map_extent : list, optional
            Map extent, defaults to None.
        annotate : bool or list, optional
            Indicates if there are annotations or a list of statistics to annotate, defaults to False.
        bias : bool, optional
            Indicates if data is biased, defaults to False.
        domain : bool, optional
            Indicates if domain shows in maps, defaults to False.
        hidedata : bool, optional
            Indicates if data points are hidden in plot, defaults to False.
        logx : bool, optional
            Indicates if the scale of the x axis is log, defaults to False.
        logy : bool, optional
            Indicates if the scale of the y axis is log, defaults to False.
        multispecies : bool, optional
            Indicates if plot has multispecies, defaults to False.
        regression : bool, optional
            Indicates if scatter plot has regression line/s, defaults to False.
        smooth : bool, int, float, optional
            Indicates if timeseries has smooth line/s or the smoothing window, defaults to False.
        threshold : bool, optional
            Indicates if plot has threshold line/s, defaults to False.
        gerrity : bool, optional
            Indicates if plot shows Gerrity scores per station
        normalise : bool, optional
            Indicates if boxplot is normalised, defaults to False.
        perstation : bool, optional
            Indicates if Taylor diagram shows one point per station, defaults to False.
        plot_options : list, optional
            List with plot options, defaults to None.
        save : bool or str, optional
            Indicates if you want to save the figure, defaults to False.
        return_plot : bool, optional
            Indicates if you want to get the figure object, defaults to False.
        format : dict, optional
            Format to overwrite the plot characteristics, defaults to None.
        width : int or float, optional
            Figure width, in inches with matplotlib; with plotly, the width in pixels of where
            the figure is shown, which only sizes the stations of the map (if not given, the plot's
            figsize in the plotly block of plot_characteristics.yaml, 700),
            defaults to None.
        height : int or float, optional
            Figure height, in inches with matplotlib; with plotly, the height in pixels of where
            the figure is shown, which only sizes the stations of the map (if not given, the plot's
            figsize in the plotly block of plot_characteristics.yaml, 450),
            defaults to None.
        networkspeci : str, optional
            Selected networkspeci for non-multispecies plots. If not passed, the first one is taken;
            for plots that compare models with observations (scatter, taylor, FAIRMODE, contingency
            table), the first one with model data in the selected stations.
        save_data : str, optional
            Indicates if you want to save data to CSV
        save_data_path : str, optional
            Path to save data, defaults to folder saved_data
        projection : str, optional
            Projection of the map (name of a cartopy.crs projection, e.g. Mollweide), defaults
            to None, which keeps the current one. It is kept for the maps made afterwards.

        Returns
        -------
        matplotlib.figure.Figure or None
            Returns the figure object if `return_plot` is True. Otherwise, displays the plot or saves it to file.
        """

        if not self.have_valid_state(data=True):
            return

        # close any previously open figures
        plt.close()

        # define default argument mutables
        if data_labels is None:
            data_labels = []
        if plot_options is None:
            plot_options = []
        if format is None:
            format = {}

        # if any of plot options are given via keywords, put them in a list (with other passed plot options)
        if annotate:
            if "annotate" not in plot_options:
                plot_options.append("annotate")
            # if passed argument is a list, then use that for stat list (if valid)
            if type(annotate) is list:
                annotation_stats = copy.deepcopy(annotate)
        if bias:
            if "bias" not in plot_options:
                plot_options.append("bias")
        if domain:
            if "domain" not in plot_options:
                plot_options.append("domain")
        if hidedata:
            if "hidedata" not in plot_options:
                plot_options.append("hidedata")
        if logx:
            if "logx" not in plot_options:
                plot_options.append("logx")
        if logy:
            if "logy" not in plot_options:
                plot_options.append("logy")
        if multispecies:
            if "multispecies" not in plot_options:
                plot_options.append("multispecies")
        if regression:
            if "regression" not in plot_options:
                plot_options.append("regression")
        if smooth:
            if "smooth" not in plot_options:
                plot_options.append("smooth")
            # if passed argument is a str/int/float, then use that for smoothing window
            if type(smooth) is str:
                try:
                    smooth = int(smooth)
                except:
                    pass
            if (type(smooth) is int) or (type(smooth) is float):
                smooth_window = int(smooth)
        if threshold:
            if "threshold" not in plot_options:
                plot_options.append("threshold")
        if gerrity:
            if "gerrity" not in plot_options:
                plot_options.append("gerrity")
        if normalise:
            if "normalise" not in plot_options:
                plot_options.append("normalise")
        if perstation:
            if "perstation" not in plot_options:
                plot_options.append("perstation")

        # get base plot type (no plot options), and plot type (with plot options)
        base_plot_type = copy.deepcopy(plot)
        if len(plot_options) > 0:
            plot_type = "{}_{}".format(base_plot_type, "_".join(plot_options))
        else:
            plot_type = copy.deepcopy(plot)

        # get zstat for required plots
        base_plot_type_split = base_plot_type.split("-")
        if (len(base_plot_type_split) > 1) & (
            base_plot_type
            not in ["periodic-violin", "fairmode-target", "fairmode-statsummary"]
        ):
            base_plot_type = base_plot_type_split[0]
            zstat = base_plot_type_split[1]
        else:
            zstat = None

        # get networkspeci to plot (for non-multispecies plots), taking first one preferentially
        if len(self.networkspecies) > 0:
            if networkspeci is None:
                networkspeci = self.networkspecies[0]
                # a plot that compares models with the observations takes the first networkspeci
                # with model data in the selected stations, as it would draw nothing otherwise
                if (
                    base_plot_type
                    in ["scatter", "taylor", "fairmode-target", "fairmode-statsummary", "contingencytable"]
                ) and ("multispecies" not in plot_options):
                    networkspecies_with_model_data = [
                        ns
                        for ns in self.networkspecies
                        if any(
                            data_label in self.selected_station_data_labels[ns]
                            for data_label in self.data_labels
                            if data_label != self.observations_data_label
                        )
                    ]
                    if networkspecies_with_model_data and (
                        networkspeci not in networkspecies_with_model_data
                    ):
                        networkspeci = networkspecies_with_model_data[0]
                if "multispecies" not in plot_options and len(self.networkspecies) > 1:
                    msg = f"There are multiple species and this is not a multispecies plot, {networkspeci} is selected"
                    if networkspeci != self.networkspecies[0]:
                        msg += ", the first one with model data in the selected stations"
                    msg += f". If you want to select a specific one pass 'networkspeci' to the plotting function 'plot' with one of these options: {self.networkspecies}."
                    show_message(self, msg)
            else:
                if networkspeci not in self.networkspecies:
                    msg = f"Networkspeci is not valid, choose from: {self.networkspecies}."
                    show_message(self, msg)
                    return
        else:
            msg = "There are no available species."
            show_message(self, msg)
            return
        speci = networkspeci.split("|")[-1]

        # do not make plot if no valid data is left, unless it does not need the data of
        # this networkspeci (as in report mode)
        if (
            base_plot_type not in ["table", "heatmap", "statsummary", "legend", "metadata"]
            and "multispecies" not in plot_options
            and not self.selected_station_data[networkspeci]
        ):
            msg = f"There is no valid data for {networkspeci}, not making {plot_type}."
            if self.temporal_colocation:
                msg += " With temporal colocation, all data needs to be valid at the same"
                msg += " times and stations, try deactivating it."
            show_message(self, msg)
            return

        if ("multispecies" in plot_options) and (
            len(np.unique(list(self.measurement_units.values()))) > 1
        ):
            msg = f"Units in the multispecies plots will be converted to 'multispecies_units' ({self.multispecies_units}) for consistency. "
            show_message(self, msg)
            if self.multispecies_units in [None, ""]:
                msg = "Please specify the units in your configuration file by adding 'multispecies_units'. "
                msg += f"Units for each network and species are: {self.measurement_units}."
                show_message(self, msg)
                return

        # for timeseries chunking
        chunk_stat = None
        chunk_resolution = None
        if base_plot_type == "timeseries":
            if zstat is not None:
                # get chunk statistic and resolution
                chunk_stat = copy.deepcopy(zstat)
                chunk_resolution = plot_type.split("-")[2].split("_")[0]

                # get zstat information
                (
                    zstat,
                    base_zstat,
                    z_statistic_type,
                    z_statistic_sign,
                    z_statistic_period,
                ) = get_z_statistic_info(zstat=chunk_stat)

                # get available chunk timeseries resolutions
                available_timeseries_chunk_resolutions = (
                    get_possible_resampling_resolutions(
                        self.active_resolution, daily_forecast=self.daily_forecast
                    )
                )

                # show warning if it is not
                if chunk_resolution not in available_timeseries_chunk_resolutions:
                    msg = f"{plot_type} cannot be created because {chunk_resolution} "
                    msg += "is not an available chunking resolution. "
                    if len(available_timeseries_chunk_resolutions) > 0:
                        msg += f"The available resolutions are: {available_timeseries_chunk_resolutions}"
                    show_message(self, msg)
                    return

                # show warning if chunk stat is MDA8 and active resolution is not hourly
                if (chunk_stat == "MDA8") and (self.active_resolution != "hourly"):
                    msg = f"{plot_type} cannot be created because {chunk_stat} "
                    msg += "is only available when active resolution is hourly."
                    show_message(self, msg)
                    return

                # show warning if chunk stat is MDA8 and chunk resolution is not daily
                if (chunk_stat == "MDA8") and (chunk_resolution != "daily"):
                    msg = f"{plot_type} cannot be created because {chunk_stat} "
                    msg += "is only available when chunk resolution is daily."
                    show_message(self, msg)
                    return

        # get zstat information
        (
            zstat,
            base_zstat,
            z_statistic_type,
            z_statistic_sign,
            z_statistic_period,
        ) = get_z_statistic_info(plot_type=plot_type)

        # if only 1 label passed for map plot, and stat is a bias statistic then throw error
        if (base_plot_type == "map") & (z_statistic_sign == "bias"):
            if labelb == "":
                msg = "Plotting a bias statistic, define labelb. Not making plot."
                show_message(self, msg)
                return
            if labela == "":
                msg = "Plotting a bias statistic, define labela. Not making plot."
                show_message(self, msg)
                return

        # a gridded lead day has no station data to compute a bias with,
        # so it can only be drawn as an absolute map (observations over its grid)
        if base_plot_type == "map":
            raw_per_data_label = dict(zip(self.data_labels, self.data_labels_raw))
            gridded_label = next(
                (
                    label
                    for label in (labela, labelb)
                    if raw_per_data_label.get(label, "").endswith("::gridded")
                ),
                None,
            )
            if gridded_label is not None:
                if z_statistic_sign == "bias":
                    msg = (
                        f"{gridded_label} is gridded data, which has no station data to compute "
                        "a bias with. Not making plot."
                    )
                    show_message(self, msg)
                    return
                if (labela != "") and (labelb != ""):
                    msg = (
                        f"{gridded_label} is gridded data, which has no station data to compare "
                        f"{labela if gridded_label == labelb else labelb} with. "
                        f"Ignoring labelb ({labelb}) and plotting the map of {labela} only."
                    )
                    show_message(self, msg)
                    labelb = ""

        # a stat-less taylor plot defaults to "r", as the dashboard does
        if (base_plot_type == "taylor") and (zstat is None):
            (
                zstat,
                base_zstat,
                z_statistic_type,
                z_statistic_sign,
                z_statistic_period,
            ) = get_z_statistic_info(plot_type="taylor-r")

        # make sure periodic, map, heatmap, taylor and table plots have a -[stat]
        if (
            base_plot_type in ["periodic", "map", "heatmap", "taylor", "table"]
            and zstat is None
        ):
            msg = f"{plot_type} plot needs a statistic -[stat]."
            show_message(self, msg)
            return

        # if bias and threshold plots are in plot options throw error
        if ("bias" in plot_options) & ("threshold" in plot_options):
            msg = "Cannot make a bias plot showing threshold lines. Not making plot."
            show_message(self, msg)
            return

        # do not make plot if hidedata is active but smooth is not in plot options
        if (
            (base_plot_type == "timeseries")
            and ("hidedata" in plot_options)
            and ("smooth" not in plot_options)
        ):
            msg = f"Cannot make {plot_type} because 'hidedata' plot option is set for "
            msg += "timeseries plot, but 'smooth' is not active. Not making plot."
            show_message(self, msg)
            return

        # do not make plot if hidedata is active but regression is not in plot options
        if (
            (base_plot_type == "scatter")
            and ("hidedata" in plot_options)
            and ("regression" not in plot_options)
        ):
            msg = f"Cannot make {plot_type} because 'hidedata' plot option is set for "
            msg += "scatter lot, but 'regression' is not active. Not making plot."
            show_message(self, msg)
            return

        # do not make Taylor diagram if statistic is not r or r2
        if (base_plot_type == "taylor") and (zstat not in ["r", "r2"]):
            msg = f"Cannot make {plot_type} because statistic is not available or defined. "
            msg += "Choose between 'taylor-r' or 'taylor-r2'. Not making plot."
            show_message(self, msg)
            return

        # do not make periodic plot if stat is MDA8
        if (base_plot_type == "periodic") and (base_zstat == "MDA8"):
            msg = f"Cannot make {plot_type} because MDA8 statistic is not available for periodic plots. Not making plot."
            show_message(self, msg)
            return

        # a "distribution-<stat>"/"histogram-<stat>" shows the spread of a
        # statistic across stations, so a single station has nothing to show
        # (see _resolve_station_statistic())
        if (
            (base_plot_type in ["distribution", "histogram"])
            and (base_zstat is not None)
            and (get_selected_station_count(self, self, networkspeci) < 2)
        ):
            msg = f"Cannot make {plot_type} because a station statistic needs at least 2 stations. Not making plot."
            show_message(self, msg)
            return

        # do not make statsummary plot if stat is MDA8, and are making periodic statistic
        if (
            (base_plot_type == "statsummary")
            and (base_zstat == "MDA8")
            and (z_statistic_period is not None)
        ):
            msg = f"Cannot make {plot_type} because MDA8 statistic is not available for periodic statistics. Not making plot."
            show_message(self, msg)
            return

        if base_plot_type in ["fairmode-target", "fairmode-statsummary"]:
            # warning for fairmode plots if species aren't PM2.5, PM10, NO2 or O3
            if speci not in ["sconco3", "sconcno2", "pm10", "pm2p5"]:
                msg = f"Fairmode plot cannot be created for {speci}."
                show_message(self, msg)
                return
            # warning for fairmode plots if resolution is not hourly or daily
            if (
                speci in ["sconco3", "sconcno2"] and self.active_resolution != "hourly"
            ) or (
                speci in ["pm10", "pm2p5"]
                and (self.active_resolution not in ["hourly", "daily"])
            ):
                msg = "Fairmode plot can only be created if the resolution is hourly (O3, NO2, PM2.5 and PM10) or daily (PM2.5 and PM10)."
                show_message(self, msg)
                return

            # skip making plot if there is no valid data; an engine without the FAIRMODE
            # plots (plotly) has no object to filter with, and the engine check below says so
            fairmode_plot = getattr(self.plotting, correct_plot_type_name(base_plot_type), None)
            if fairmode_plot is not None:
                data, valid_station_idxs = fairmode_plot.filter_data(networkspeci)
                if not any(valid_station_idxs):
                    self.logger.info(f"No data after filtering by coverage for {speci}.")
                    return

        if base_plot_type == "contingencytable":
            # warning for contingency table if species aren't PM2.5, PM10, NO2, O3, or SO2
            if speci not in ["sconco3", "sconcno2", "pm10", "pm2p5", "sconcso2"]:
                msg = f"Contingency table cannot be created for {speci}."
                show_message(self, msg)
                return
            # warning for contingency table if resolution is not hourly
            if self.active_resolution != "hourly":
                msg = (
                    "Contingency table can only be created if the resolution is hourly."
                )
                show_message(self, msg)
                return

            if (not self.temporal_colocation) or (len(self.data_labels) == 1):
                # do not make contingencytable if temporal colocation if off
                if not self.temporal_colocation:
                    msg = f"Cannot make {plot_type} plots without activating the temporal colocation."
                # do not make contingencytable if no model is loaded
                else:
                    msg = f"Cannot make {plot_type} plots without loading models."
                show_message(self, msg)
                return

        # get data labels for plot
        if len(data_labels) == 0:
            data_labels = copy.deepcopy(self.data_labels)
        # if any passed data labels are not available then pass warning
        else:
            invalid_data_labels = [
                data_label
                for data_label in data_labels
                if data_label not in self.data_labels
            ]
            data_labels = [
                data_label
                for data_label in data_labels
                if data_label in self.data_labels
            ]
            if len(data_labels) == 0:
                msg = "None of the passed data labels are available. Not making plot."
                show_message(self, msg)
                return
            elif len(invalid_data_labels) > 0:
                msg = "Passed data labels {} are not available.".format(
                    invalid_data_labels
                )
                show_message(self, msg)

        # models can be loaded but have no data for this networkspeci (e.g. no files for this
        # species), then the plot would only have observations and draw nothing
        if (
            base_plot_type
            in ["scatter", "taylor", "fairmode-target", "fairmode-statsummary", "contingencytable"]
        ) and ("multispecies" not in plot_options):
            valid_data_labels = self.selected_station_data_labels[networkspeci]
            if valid_data_labels and not any(
                data_label in valid_data_labels
                for data_label in data_labels
                if data_label != self.observations_data_label
            ):
                msg = f"Cannot make {plot_type} plots as there is no model data for {networkspeci} in the selected stations."
                show_message(self, msg)
                return

        # set plot characteristics
        self.plot_characteristics = dict()
        valid_plot = self.plotting.set_plot_characteristics(
            [plot_type], format=format, data_labels=data_labels
        )

        # if after setting plot charateristics it has been determined plot is not valid, then return
        if not valid_plot:
            return

        # adjust plot option attributes if passed
        if ("annotation_stats" in locals()) & (
            "annotate_stats" in self.plot_characteristics[plot_type]
        ):
            self.plot_characteristics[plot_type]["annotate_stats"] = annotation_stats
        if ("smooth_window" in locals()) & (
            "smooth" in self.plot_characteristics[plot_type]
        ):
            self.plot_characteristics[plot_type]["smooth"]["window"] = smooth_window

        # set the projection of maps if passed, which is kept for the maps made afterwards
        if (projection is not None) and (base_plot_type == "map"):
            if not hasattr(ccrs, str(projection)):
                self.logger.error(
                    "Projection {} is not available in cartopy.crs".format(projection)
                )
                return
            self.plot_characteristics_templates["map"]["projection"] = projection
            self.plotcrs = getattr(ccrs, projection)()

        # if map extent passed not passed as argument, set it as value from .conf in memory
        if (not map_extent) and (self.map_extent):
            map_extent = copy.deepcopy(self.map_extent)

        # get plotting function, stopping if the engine cannot draw this plot
        if base_plot_type in ["fairmode-target", "fairmode-statsummary"]:
            func_name = "make_{}".format(correct_plot_type_name(base_plot_type))
        elif base_plot_type != "legend":
            func_name = "make_{}".format(base_plot_type.split("-")[0])
        
        # check the engine can draw it (settings/available_inputs.yaml): its plotting class
        # also has the matplotlib functions it inherits, which do not draw with plotly
        if base_plot_type != "legend":
            engine_plots = (
                self.available_plotly_plots
                if self.engine == "plotly"
                else self.available_matplotlib_plots
            )
            if base_plot_type not in engine_plots:
                self.logger.error(
                    "Plot type {} is not available with the {} engine".format(
                        plot_type, self.engine
                    )
                )
                return
            func = getattr(self.plotting, func_name)

        # create figure, and axes if the engine has them (main_gs is the matplotlib grid
        # that has the plot in its first row and room for the legend in the second)
        fig, relevant_ax, main_gs = self.plotting.create_figure(
            plot_type, base_plot_type, networkspeci, width, height, legend
        )

        # set boolean on whether to plot obs in legend or not, and relevant data labels (data labels plotted)
        if (
            (base_plot_type == "scatter")
            or ("bias" in plot_options)
            or (z_statistic_sign == "bias")
        ):
            set_obs_legend = False
            relevant_data_labels = list(self.experiments.values())
        else:
            relevant_data_labels = copy.deepcopy(data_labels)

        # if multispecies is active then use all networkspecies, otherwise take first
        if "multispecies" in plot_options:
            networkspecies = copy.deepcopy(self.networkspecies)
        # take first defined networkspeci
        else:
            networkspecies = [networkspeci]

        # gridded data is only set for maps, used later to describe it in the title
        grid_data = None

        # gridded models are only shown in the legend of a map drawn over their grid,
        # as they are not used in any other plot
        raw_per_data_label = dict(zip(self.data_labels, self.data_labels_raw))
        legend_data_labels = [
            data_label
            for data_label in data_labels
            if not raw_per_data_label.get(data_label, "").endswith("::gridded")
        ]

        # legend plot (on its own axis)
        if base_plot_type == "legend":
            legend_handles = self.legend(
                plot_type, data_labels=legend_data_labels, set_obs=set_obs_legend
            )
            relevant_ax.legend(**legend_handles)

        # map plot
        elif base_plot_type == "map":
            # get map data labels to plot
            # if no specific labels defined then take first data label and give warning
            if (labela == "") & (labelb == ""):
                labela = data_labels[0]
                msg = "No specific data labels set, plotting first available data label: {}.".format(
                    labela
                )
                show_message(self, msg)
            # labelb defined but labela for some reason, set labela to be labelb, and labelb empty str
            elif labela == "":
                labela = copy.deepcopy(labelb)
                labelb = ""
            # set map title
            if z_statistic_sign == "absolute":
                map_title = "{}".format(labela)
            elif z_statistic_sign == "bias":
                map_title = "{}".format(labelb)

            # get gridded statistic for all loaded period (if there is grid data),
            # not in bias maps, as the grid is an absolute field
            grid_lat, grid_lon = None, None
            grid_lead_days = None
            if labelb == "":
                grid_lead_days = get_map_grid_forecast_lead_days(self, labela)
                grid_data, grid_lat, grid_lon = get_gridded_statistic(
                    self, networkspeci, zstat, data_label=labela, lead_days=grid_lead_days
                )

            func(
                # PlottingPlotly draws on the plotly figure, PlottingMatplotlib on the matplotlib axis
                fig if self.engine == "plotly" else relevant_ax,
                networkspeci,
                self.plot_characteristics[plot_type],
                plot_options,
                zstat=zstat,
                labela=labela,
                labelb=labelb,
                var=grid_data,
                lat=grid_lat,
                lon=grid_lon,
                map_extent=map_extent,
            )
        
        # periodic plot
        elif base_plot_type == "periodic":
            func(
                relevant_ax,
                networkspeci,
                data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                zstat=zstat,
            )
        # make statsummary plot
        elif base_plot_type == "statsummary":
            # get stats to plot
            if "bias" in plot_options:
                stats_to_plot = self.plot_characteristics[plot_type]["model_bias"]
            else:
                stats_to_plot = self.plot_characteristics[plot_type]["basic"]

            # create empty dataframe with networkspecies and subsections
            index = pd.MultiIndex.from_product(
                [self.networkspecies, self.subsections, relevant_data_labels],
                names=["networkspecies", "subsections", "labels"],
            )
            stats_df = pd.DataFrame(
                np.nan, index=index, columns=stats_to_plot, dtype=np.float64
            )

            # fill dataframe
            is_initial = copy.deepcopy(self.initialised)
            kwargs = copy.deepcopy(self.kwargs)
            
            # save current subsection
            orig_ss = copy.deepcopy(self.subsection)
            
            # the website (ines-providentia) switches temporal colocation after reading by setting
            # temporal_colocation, as the Temporal checkbox of the dashboard (filtering keeps the
            # stations with and without colocation); library users reinitiate the class with it
            # instead (see Library.md). set_config below would set it back to its value when the
            # class was initialised, so the current value is kept (it cannot change per
            # subsection, see fixed_section_vars in init.yaml)
            orig_temporal_colocation = copy.deepcopy(self.temporal_colocation)
            # with only the current subsection, and the data in its initial state, filtering
            # again would give the same data, so the statistics are calculated from it
            refilter = (self.subsections != [self.subsection]) or (not is_initial)
            for ss in self.subsections:
                if refilter:
                    kwargs["subsection"] = ss
                    self.set_config(**kwargs)
                    self.temporal_colocation = orig_temporal_colocation
                    # filter data
                    self.reset(initialise=True)
                for ns in networkspecies:
                    for dl in relevant_data_labels:
                        stats_per_data_label = []
                        for stp in stats_to_plot:
                            # get zstat information
                            (
                                zstat,
                                base_zstat,
                                z_statistic_type,
                                z_statistic_sign,
                                z_statistic_period,
                            ) = get_z_statistic_info(zstat=stp)
                            # calculate statistic
                            if dl in self.selected_station_data_labels[ns]:
                                # if relevant stat is modbias stat, then ensure temporal colocation is active
                                if (
                                    (base_plot_type == "statsummary")
                                    and (stp in self.modbias_stats)
                                    and (
                                        (not self.temporal_colocation)
                                        or (len(self.data_labels) == 1)
                                    )
                                ):
                                    stats_per_data_label.append(np.nan)
                                # otherwise calculate statistic
                                else:
                                    if z_statistic_sign == "bias":
                                        stats_per_data_label.append(
                                            calculate_statistic(
                                                self,
                                                self,
                                                ns,
                                                zstat,
                                                [self.observations_data_label],
                                                [dl],
                                            )
                                        )
                                    else:
                                        stats_per_data_label.append(
                                            calculate_statistic(
                                                self, self, ns, zstat, [dl], []
                                            )
                                        )
                            else:
                                stats_per_data_label.append(np.nan)

                        # get floats instead of arrays with 1 element each and save
                        stats_per_data_label = [
                            stat_per_data_label[0]
                            if isinstance(stat_per_data_label, np.ndarray)
                            else stat_per_data_label
                            for stat_per_data_label in stats_per_data_label
                        ]

                        # put data in dataframe
                        stats_df.loc[(ns, ss, dl)] = stats_per_data_label

                # remove subsection variables from memory (if have subsections)
                # do not remove fixed section variables
                for k in self.subsection_opts:
                    if k not in self.fixed_section_vars:
                        try:
                            vars(self).pop(k)
                        except:
                            pass

            # make plot
            func(
                # PlottingPlotly draws on the plotly figure, PlottingMatplotlib on the matplotlib axis
                fig if self.engine == "plotly" else relevant_ax,
                networkspeci,
                relevant_data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                stats_to_plot,
                plotting_paradigm="summary",
                stats_df=stats_df,
            )

            # re-filter for original subsection
            if refilter:
                kwargs["subsection"] = orig_ss
                self.set_config(**kwargs)
                self.temporal_colocation = orig_temporal_colocation
                if is_initial:
                    self.reset(initialise=True)
                else:
                    self.reset()

        # make heatmap / table plot
        elif base_plot_type in ["heatmap", "table"]:
            # create empty dataframe with networkspecies and subsections
            index = pd.MultiIndex.from_product(
                [networkspecies, self.subsections],
                names=["networkspecies", "subsections"],
            )
            stats_df = pd.DataFrame(
                np.nan, index=index, columns=relevant_data_labels, dtype=np.float64
            )

            # fill dataframe
            is_initial = copy.deepcopy(self.initialised)
            kwargs = copy.deepcopy(self.kwargs)
            # save current subsection
            orig_ss = copy.deepcopy(self.subsection)
            
            # the website (ines-providentia) switches temporal colocation after reading by setting
            # temporal_colocation, as the Temporal checkbox of the dashboard (filtering keeps the
            # stations with and without colocation); library users reinitiate the class with it
            # instead (see Library.md). set_config below would set it back to its value when the
            # class was initialised, so the current value is kept (it cannot change per
            # subsection, see fixed_section_vars in init.yaml)
            orig_temporal_colocation = copy.deepcopy(self.temporal_colocation)
            # with only the current subsection, and the data in its initial state, filtering
            # again would give the same data, so the statistics are calculated from it
            refilter = (self.subsections != [self.subsection]) or (not is_initial)
            for ss in self.subsections:
                if refilter:
                    kwargs["subsection"] = ss
                    self.set_config(**kwargs)
                    self.temporal_colocation = orig_temporal_colocation
                    # filter data
                    self.reset(initialise=True)
                for ns in networkspecies:
                    stat_per_data_labels = []
                    for dl in relevant_data_labels:
                        # calculate statistic
                        if dl in self.selected_station_data_labels[ns]:
                            if z_statistic_sign == "bias":
                                stat_per_data_labels.append(
                                    calculate_statistic(
                                        self,
                                        self,
                                        ns,
                                        zstat,
                                        [self.observations_data_label],
                                        [dl],
                                    )
                                )
                            else:
                                stat_per_data_labels.append(
                                    calculate_statistic(self, self, ns, zstat, [dl], [])
                                )
                        else:
                            stat_per_data_labels.append(np.nan)

                    # get floats instead of arrays with 1 element each and save
                    stat_per_data_labels = [
                        stat_per_data_label[0]
                        if isinstance(stat_per_data_label, np.ndarray)
                        else stat_per_data_label
                        for stat_per_data_label in stat_per_data_labels
                    ]

                    # put data in dataframe
                    stats_df.loc[(ns, ss)] = stat_per_data_labels

                # remove subsection variables from memory (if have subsections)
                # do not remove fixed section variables
                for k in self.subsection_opts:
                    if k not in self.fixed_section_vars:
                        try:
                            vars(self).pop(k)
                        except:
                            pass

            # make plot
            func(
                # PlottingPlotly draws on the plotly figure, PlottingMatplotlib on the matplotlib axis
                fig if self.engine == "plotly" else relevant_ax,
                networkspeci,
                relevant_data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                zstat,
                plotting_paradigm="summary",
                stats_df=stats_df,
            )

            # re-filter for original subsection
            if refilter:
                kwargs["subsection"] = orig_ss
                self.set_config(**kwargs)
                self.temporal_colocation = orig_temporal_colocation
                if is_initial:
                    self.reset(initialise=True)
                else:
                    self.reset()

        # make timeseries plot
        elif base_plot_type == "timeseries":
            func(
                # PlottingPlotly draws on the plotly figure, PlottingMatplotlib on the matplotlib axis
                fig if self.engine == "plotly" else relevant_ax,
                networkspeci,
                data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                chunk_stat=chunk_stat,
                chunk_resolution=chunk_resolution,
            )

        # make taylor diagram plot
        elif base_plot_type == "taylor":
            stddev_max = self.selected_station_stddev_max[networkspeci]
            func(
                relevant_ax,
                networkspeci,
                data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                zstat=zstat,
                stddev_max=stddev_max,
            )

        # make distribution/histogram plot
        elif base_plot_type in ["distribution", "histogram"]:
            func(
                # PlottingPlotly draws on the plotly figure, PlottingMatplotlib on the matplotlib axis
                fig if self.engine == "plotly" else relevant_ax,
                networkspeci,
                data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
                # e.g. "distribution-r" - the statistic's own per-station value
                zstat=base_zstat if zstat else None,
            )

        # other plots
        elif base_plot_type != "legend":
            func(
                relevant_ax,
                networkspeci,
                data_labels,
                self.plot_characteristics[plot_type],
                plot_options,
            )

        # get relevant station inds
        if self.temporal_colocation:
            inds_array = self.valid_station_inds_temporal_colocation
        else:
            inds_array = self.valid_station_inds

        # a gridded forecast label has no station data, so its map shows the observations
        # over its grid (see make_map), whose stations are counted
        station_labela = labela
        if (base_plot_type == "map") and raw_per_data_label.get(labela, "").endswith("::gridded"):
            if self.observations_data_label in self.data_labels:
                station_labela = self.observations_data_label
            else:
                station_labela = ""

        # the selected stations if any (see select_stations), as the plots use them, otherwise
        # the valid stations of the labels
        if hasattr(self, "relative_selected_station_inds"):
            station_inds = self.relative_selected_station_inds
        elif station_labela != "":
            labela_station_inds = inds_array[networkspeci][station_labela]
            if labelb == "":
                station_inds = copy.deepcopy(labela_station_inds)
            else:
                labelb_station_inds = inds_array[networkspeci][labelb]
                station_inds = np.unique([labela_station_inds, labelb_station_inds])
        else:
            label_station_inds = []
            if data_labels:
                dls = copy.deepcopy(data_labels)
            else:
                dls = copy.deepcopy(self.data_labels)
            for dl in dls:
                if ("bias" in plot_options) & (dl == self.observations_data_label):
                    continue
                label_station_inds.extend(inds_array[networkspeci][dl])
            station_inds = np.unique(label_station_inds)

        # get number of total available stations, and individual station information if just have 1 station
        n_stations = len(station_inds)
        if n_stations == 1:
            station_ind = station_inds[0]
            current_lon = round(self.station_longitudes[networkspeci][station_ind], 2)
            current_lat = round(self.station_latitudes[networkspeci][station_ind], 2)
            current_station_name = self.station_names[networkspeci][station_ind]
            current_station_reference = self.station_references[networkspeci][
                station_ind
            ]
        elif n_stations == 0:
            self.logger.error(
                "No valid stations for {} in {} subsection. Not making {} plot".format(
                    networkspeci, self.subsection, plot_type
                )
            )
            return

        # set xlabel / ylabel
        if base_plot_type == "periodic" or (
            (base_plot_type == "timeseries")
            and (chunk_stat is not None)
            and (chunk_resolution is not None)
        ):
            if not ylabel:
                if z_statistic_type == "basic":
                    ylabel = self.basic_stats[base_zstat]["label"]
                    ylabel_units = self.basic_stats[base_zstat]["units"]
                else:
                    ylabel = self.modbias_stats[base_zstat]["label"]
                    ylabel_units = self.modbias_stats[base_zstat]["units"]
                if ylabel_units == "[measurement_units]":
                    ylabel_units = self.measurement_units[networkspeci]
                if ylabel_units != "":
                    ylabel += " [{}]".format(ylabel_units)

        elif base_plot_type not in [
            "legend",
            "metadata",
            "map",
            "heatmap",
            "table",
            "statsummary",
            "taylor",
        ]:
            if not xlabel:
                # "distribution-<stat>"/"histogram-<stat>" x-axis is the stat's own label/units
                if (base_plot_type in ["distribution", "histogram"]) and (
                    base_zstat is not None
                ):
                    stats_dict = {**self.basic_stats, **self.modbias_stats}
                    stat_settings = stats_dict[base_zstat]
                    xlabel = stat_settings["label"]
                    stat_units = stat_settings["units"]
                    if stat_units == "[measurement_units]":
                        stat_units = self.measurement_units[networkspeci]
                    if stat_units:
                        xlabel += " [{}]".format(stat_units)
                elif "xlabel" in self.plot_characteristics[plot_type]:
                    xlabel = self.plot_characteristics[plot_type]["xlabel"]["xlabel"]
                    if "[measurement_units]" in xlabel:
                        xlabel = xlabel.replace(
                            "[measurement_units]",
                            "[{}]".format(self.measurement_units[networkspeci]),
                        )

            if not ylabel:
                if "ylabel" in self.plot_characteristics[plot_type]:
                    ylabel = self.plot_characteristics[plot_type]["ylabel"]["ylabel"]
                    if "[measurement_units]" in ylabel:
                        ylabel = ylabel.replace(
                            "[measurement_units]",
                            "[{}]".format(self.measurement_units[networkspeci]),
                        )

        # set title
        if not title:
            if (zstat is not None) & (base_plot_type not in ["statsummary"]):
                if "axis_title" in self.plot_characteristics[plot_type]:
                    title = self.plot_characteristics[plot_type]["axis_title"]["label"]
                    if title == "":
                        stat_label = generate_colourbar_detail(
                            self,
                            zstat,
                            0,
                            1,
                            self.plot_characteristics[plot_type],
                            networkspeci,
                            only_label=True,
                        )
                        if "[" in stat_label:
                            stat_label = stat_label.split("[")[0].strip()
                        if n_stations == 1:
                            title = "{} for {}, {} ({:.{}f}, {:.{}f})".format(
                                stat_label,
                                current_station_reference,
                                current_station_name,
                                current_lon,
                                self.plot_characteristics[plot_type][
                                    "round_decimal_places"
                                ]["title"],
                                current_lat,
                                self.plot_characteristics[plot_type][
                                    "round_decimal_places"
                                ]["title"],
                            )
                            if base_plot_type == "map":
                                title = "{} {}".format(map_title, title)
                                # describe the grid drawn under the stations
                                if grid_data is not None:
                                    title += " + " + get_grid_title(self, labela, lead_days=grid_lead_days)

                        else:
                            if zstat in ["NStations", "NUniqueStations"]:
                                title = "{}".format(stat_label)
                            else:
                                title = "{} at {} stations".format(
                                    stat_label, n_stations
                                )
                            if base_plot_type == "map":
                                title = "{} {}".format(map_title, title)
                                # describe the grid drawn under the stations
                                if grid_data is not None:
                                    title += " + " + get_grid_title(self, labela, lead_days=grid_lead_days)

            elif base_plot_type not in ["legend", "metadata"]:
                if "axis_title" in self.plot_characteristics[plot_type]:
                    title = self.plot_characteristics[plot_type]["axis_title"]["label"]
                    if title == "":
                        if n_stations == 1:
                            title = "{}, {} ({:.{}f}, {:.{}f})".format(
                                current_station_reference,
                                current_station_name,
                                current_lon,
                                self.plot_characteristics[plot_type][
                                    "round_decimal_places"
                                ]["title"],
                                current_lat,
                                self.plot_characteristics[plot_type][
                                    "round_decimal_places"
                                ]["title"],
                            )
                        else:
                            title = "{} stations".format(n_stations)

                    if base_plot_type in ["fairmode-target", "fairmode-statsummary"]:
                        speci = networkspeci.split("|")[1]
                        title += "\n{}".format(fairmode_settings[speci]["title"])

        # keep gridded models in the legend only on a map drawn over their grid
        if (base_plot_type == "map") and (grid_data is not None):
            legend_data_labels = data_labels

        # set title and, where the engine has axes, format them and add legend and colourbar
        self.plotting.format_figure(
            fig,
            relevant_ax,
            main_gs,
            plot_type,
            base_plot_type,
            networkspeci,
            plot_options,
            title=title,
            xlabel=xlabel,
            ylabel=ylabel,
            relevant_data_labels=relevant_data_labels,
            legend_data_labels=legend_data_labels,
            legend=legend,
            set_obs_legend=set_obs_legend,
            cb=cb,
            zstat=zstat,
            labela=labela,
            map_extent=map_extent,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

        # download data to CSV file
        if save_data:
            self.logger.info("Downloading data...")
            download_plot_data_to_csv(
                self,
                self,
                base_plot_type,
                plot_type,
                plot_options,
                save_data_path,
                networkspeci,
                labela,
                labelb,
            )

        # if save is passed then save plot and return
        if save:
            # if save is boolean then auto generate fname
            if type(save) is bool:
                figure_fname = join(PROVIDENTIA_ROOT, "plots/{}.png".format(plot_type))
            else:
                figure_fname = copy.deepcopy(save)
            self.logger.info("Saving {} figure to {}".format(plot_type, figure_fname))
            # save figure
            plt.savefig(figure_fname, bbox_inches="tight")
            return None
        # elif return_plot is passed then return plot axis/axes
        elif return_plot:
            return fig
        # otherwise show plot
        else:
            plt.show()

    def colourbar(self, fig, plot_ax, stat, networkspeci, plot_type, label_units=None):
        """
        Wrapper method to make a colourbar.

        Parameters
        ----------
        fig : matplotlib.figure.Figure
            Figure object to which the colourbar will be added.
        plot_ax : matplotlib.axes.Axes
            Axis for the main plot.
        stat : str
            Statistic to display in the colourbar.
        networkspeci : str
            Network and species (e.g. EBAS|sconco3) for which the colourbar applies.
        plot_type : str
            Plot type, used to fetch plot characteristics.
        label_units : str, optional
            Units to display in the colourbar label when the statistic uses
            measurement units (default is None).

        Returns
        -------
        matplotlib.axes.Axes
            Axis object of the created colourbar.
        """

        # create cb axis
        cb_ax = fig.add_axes(self.plot_characteristics[plot_type]["cb"]["position"])
        cb_ax.set_rasterized(True)

        if (
            (label_units is None)
            and ("multispecies" in plot_type.split("_")[1:])
            and (self.multispecies_units not in [None, ""])
        ):
            label_units = self.multispecies_units

        # generate colourbar
        generate_colourbar(
            self,
            [plot_ax],
            [cb_ax],
            stat,
            self.plot_characteristics[plot_type],
            networkspeci,
            label_units=label_units,
        )

        return cb_ax

    def legend(self, plot_type, data_labels=None, set_obs=True, map_grid_data_label=None):
        """
        Wrapper method to make legend.

        Parameters
        ----------
        plot_type : str
            Plot type for which the legend will be generated.
        data_labels : list, optional
            Data arrays to plot, by default None.
        set_obs : bool, optional
            Indicates if observations appear on the legend, by default True.
        map_grid_data_label : str, optional
            Data label whose lead day is drawn on the map grid, by default None. In day
            forecast mode the gridded square is only shown next to it.

        Returns
        -------
        dict
            Legend handles for the plot.
        """

        if plot_type == "legend":
            legend_characteristics = self.plot_characteristics["legend"]
        elif "legend" in self.plot_characteristics[plot_type]:
            legend_characteristics = self.plot_characteristics[plot_type]["legend"]
        else:
            msg = "'legend' not defined for plot type in plot_characteristics.yaml"
            show_message(self, msg)
            return

        legend_handles = self.plotting.make_legend_handles(
            legend_characteristics, data_labels=data_labels, set_obs=set_obs,
            map_grid_data_label=map_grid_data_label,
        )

        return legend_handles["plot"]

    def statistic(
        self, stat, labela="", labelb="", per_station=False, period=None, chunk=None
    ):
        """
        Wrapper method to calculate statistic/s.

        Parameters
        ----------
        stat : str
            Statistic to calculate.
        labela : str, optional
            Label of first dataset, by default ''.
        labelb : str, optional
            Label of second dataset (if defined then a bias statistic is calculated), by default ''.
        per_station : bool, optional
            Indicates if the statistic should be calculated per station or integrated for all stations, by default False.
        period : str, optional
            Period to group data into for calculation of statistics. Current options: 'hour', 'dayofweek', 'month'.
        chunk : str, optional
            Chunked temporal window to calculate statistics for. Current options: 'daily', 'monthly', 'annual'.

        Returns
        -------
        np.ndarray
            Calculated statistic values.
        """

        if not self.have_valid_state(data=True):
            return

        # if no specific labels defined then take first data label and give warning
        if (labela == "") & (labelb == ""):
            labela = self.data_labels[0]
            msg = "No specific data labels set, plotting first available data label: {}.".format(
                labela
            )
            show_message(self, msg)
        # labelb defined but labela for some reason, set labela to be labelb, and labelb empty str
        elif labela == "":
            labela = copy.deepcopy(labelb)
            labelb = ""

        # get zstat information
        (
            zstat,
            base_zstat,
            z_statistic_type,
            z_statistic_sign,
            z_statistic_period,
        ) = get_z_statistic_info(zstat=stat)

        # combine basic and modbias stats dicts together
        stats_dict = {**self.basic_stats, **self.modbias_stats}

        # check desired statistic is defined in stats dict
        if base_zstat not in stats_dict:
            msg = f"{base_zstat} not defined in Providentia's statistical library. Cannot calculate statistic."
            show_message(self, msg)
            return

        # if only 1 label passed and stat is a bias statistic then throw error
        elif (z_statistic_sign == "bias") & (labelb == ""):
            msg = "Calculating a bias statistic, and only 1 label is set. Cannot calculate statistic."
            show_message(self, msg)
            return

        # if calculating bias stat but temporal_colocation is not active, then throw error
        elif (z_statistic_type == "modbias") & (not self.temporal_colocation):
            msg = f"To calculate the model bias stat {zstat}, temporal_colocation must be set to True. Cannot calculate statistic."
            show_message(self, msg)
            return

        # throw error if both period and chunk are given
        elif (period is not None) & (chunk is not None):
            msg = "Cannot calculate statistic when both 'period' and 'chunk' are given."
            show_message(self, msg)
            return

        # get networkspeci to calculate for
        networkspeci = self.networkspecies[0]
        if len(self.networkspecies) > 1:
            msg = "More than 1 network or species defined, can only calculate for 1. Taking {}.".format(
                networkspeci
            )
            show_message(self, msg)

        # calculate statistic
        stat = calculate_statistic(
            self,
            self,
            networkspeci,
            stat,
            [labela],
            [labelb],
            per_station=per_station,
            period=period,
            chunk_resolution=chunk,
        )

        return stat

    def set_config(self, **kwargs):
        """
        Wrapper method to set configuration variables.

        Parameters
        ----------
        **kwargs : dict
            Optional command-line arguments that override default configuration values.

        Returns
        -------
        bool
            True if configuration is successfully set, False if there is an error.
        """

        # if have forecast active then save current model variable in memory as will want to set it again
        # after resetting configuration variables, as are not re-reading
        forecast_models = None
        if hasattr(self, "forecast"):
            if len(self.forecast) != 0:
                if self.experiments:
                    forecast_models = copy.deepcopy(self.experiments)

        # initialise default configuration variables
        # modified by passed arguments, if given
        self.provconf = ProvConfiguration(self, **kwargs)

        # for any passed arguments not in default Providentia variables, now set them to self
        # (aliases, e.g. model for experiments, are kept as parsed by ProvConfiguration, as
        # check_validity moves their parsed value to the destination field)
        alias_options = [option for options in self.aliases.values() for option in options]
        for kwarg in kwargs:
            if (kwarg not in self.provconf.init) and (kwarg not in alias_options):
                setattr(self, kwarg, kwargs[kwarg])

        # update variables to set from config file
        self.from_conf = False
        # subsection variables, none without a configuration file or a subsection (they are
        # removed after each plot of statistics, see plot)
        self.subsection_opts = {}

        if self.config != "":
            read_conf = False
            if os.path.exists(self.config):
                read_conf = True
            else:
                if os.path.exists(join(self.config_dir, self.config)):
                    self.config = join(self.config_dir, self.config)
                    read_conf = True
            if read_conf:
                load_conf(self, self.config)
                self.from_conf = True
            else:
                error = "Error: The path to the configuration file passed as an argument does not exist."
                self.logger.error(error)
                return
        else:
            # without configuration file, fields are taken from the passed arguments
            # or the defaults (as in the dashboard without configuration file)
            self.provconf.check_validity()

            # there are no sections or subsections, so a placeholder is set
            # for the loops over subsections (e.g. in statsummary, heatmap and table plots)
            self.section = ", ".join(
                "{}|{}".format(network, speci)
                for network, speci in zip(self.network, self.species)
            )
            self.subsection = copy.deepcopy(self.section)
            self.subsections = [self.section]

            # overwrite models variable if forecast active
            if forecast_models is not None:
                self.experiments = forecast_models

            return True

        # parse section
        # if section name provided, try and use that
        # otherwise take first defined section name
        self.sections = copy.deepcopy(self.parent_section_names)

        # check if configuration file has a section title
        if len(self.sections) == 0:
            error = "Error: No sections were found in the configuration file, make sure to name them using square brackets."
            self.logger.error(error)
            return

        self.have_section = False
        if hasattr(self, "section"):
            # check that section actually exists
            if self.section in self.all_sections:
                self.have_section = True
            else:
                error = "Error: The section specified in the command line ({0}) does not exist.".format(
                    self.section
                )
                error += "\nTip: For subsections, add the name of the parent section followed by an interpunct (·) "
                error += "before the subsection name (e.g. SECTIONA·Spain). Available: {0}".format(
                    self.all_sections
                )
                self.logger.error(error)
                return

        if not self.have_section:
            self.section = self.sections[0]
            if len(self.sections) > 1:
                msg = "Taking first defined section ({}).".format(self.section)
                show_message(self, msg)

        # update self with section variables (if not overwritten by kwargs)
        self.section_opts = self.sub_opts[self.section]
        for k, val in self.section_opts.items():
            if k not in kwargs:
                setattr(self, k, self.provconf.parse_parameter(k, val))

        # parse subsection (if not already parsed from section)
        # if subsection name is provided, try and use that
        # otherwise take first defined subsection name
        # if have no subsections, section is set as subsection name
        have_subsection = False
        # get subsection names
        self.subsections = [
            subsection_name
            for subsection_name in self.subsection_names
            if self.section == subsection_name.split("·")[0]
        ]
        self.subsections_reduced = [
            subsection_name.split("·")[1] for subsection_name in self.subsections
        ]

        # give warning if have previously defined subsection in section name, but it is defined again
        if (hasattr(self, "subsection")) & ("·" in self.section):
            msg = "Defined subsection {} is not taken into account as it is already passed in section {}.".format(
                self.subsection, self.section
            )
            show_message(self, msg)

        # check that subsection actually exists if defined
        elif (hasattr(self, "subsection")) & ("·" not in self.section):
            if self.subsection in self.subsections:
                have_subsection = True
            elif self.subsection in self.subsections_reduced:
                have_subsection = True
                self.subsection = self.subsections[
                    self.subsections_reduced.index(self.subsection)
                ]
            elif self.subsection == self.section:
                have_subsection = True
            else:
                msg = "Defined subsection {} does not exist in configuration file.".format(
                    self.subsection
                )
                show_message(self, msg)

        # reduce multiple subsections to first one if none defined
        if len(self.subsections) > 0:
            if not have_subsection:
                self.subsection = self.subsections[0]
                have_subsection = True
                if len(self.subsections) > 1:
                    msg = "Using the first defined subsection ({}).".format(
                        self.subsection
                    )
                    show_message(self, msg)
        else:
            self.subsections = [self.section]
            self.subsection = self.subsections[0]

        # update self with subsection variables (if have subsection)
        if have_subsection:
            # get subsection variables, with the section's values for the fields fixed per section
            self.subsection_opts = get_subsection_opts(self)

            # update subsection variables (if not overwritten by kwargs)
            for k, val in self.subsection_opts.items():
                if k not in kwargs:
                    setattr(self, k, self.provconf.parse_parameter(k, val))

        # now all variables have been parsed, check validity of those, throwing errors where necessary
        self.provconf.check_validity()

        # overwrite models variable if forecast active
        if forecast_models is not None:
            self.experiments = forecast_models

        return True

    def print_config(self, conf=None, config=None):
        """
        Print selected configuration file to the console.

        Parameters
        ----------
        conf : str, optional
            Configuration file name, defaults to None.
        config : str, optional
            Alternative Configuration file name, defaults to None.
            If both conf and config are None, the currently loaded configuration file is printed.
        """

        # if conf or config not None, then print that file
        if conf:
            pass
        elif config:
            conf = copy.deepcopy(config)
        # otherwise take it to be file previously loaded
        else:
            if not self.have_valid_state(data=False):
                msg = "No valid configuration was passed"
                show_message(self, msg)
                return
            # nothing to print if the configuration was only set from arguments
            if self.config == "":
                msg = "No configuration file was passed, the configuration was set from arguments."
                show_message(self, msg)
                return
            conf = copy.deepcopy(self.config)

        # check if file exists
        if not os.path.exists(conf):
            # check if file exists inside configurations folder
            if os.path.exists(join(self.config_dir, conf)):
                conf = join(self.config_dir, conf)
            else:
                msg = "The passed .conf file: '{}' does not exist.".format(conf)
                show_message(self, msg)
                return

        # open and read if it exists
        with open(conf, "r") as f:
            self.logger.info(f.read())

    def available_models(self):
        """
        Get models with data for the networks, species, resolution and dates of the
        configuration, as listed in the models window of the dashboard.

        Returns
        -------
        dict
            Models and whether they have interpolated and gridded data, sorted by model
            (e.g. {"cams61_monarch_ph2-eu-000": {"interpolated": True, "gridded": False}}).
        """

        if not self.have_valid_state(data=False):
            return {}

        # update available models for selected fields
        get_valid_models(
            self,
            self.start_date,
            self.end_date,
            self.resolution,
            self.networkspecies
        )

        # models are nested per network (interpolated) or domain (gridded), resolution and species
        # (e.g. {"EBAS": {"hourly": {"sconco3": {"cams61-eu-000": ["201801", ...]}}}})
        models = {}
        for model_type, model_data in self.available_model_data.items():
            for resolutions in model_data.values():
                for species in resolutions.values():
                    for speci_models in species.values():
                        for model in speci_models:
                            models.setdefault(model, {"interpolated": False, "gridded": False})
                            models[model][model_type] = True

        return dict(sorted(models.items()))

    def __str__(self):
        """
        Set the active configuration as the string representation.

        Returns
        -------
        str
            Empty string after printing the active configuration to the console.
        """

        self.print_config(conf=self.config)
        return ""

    def save(self, fname="", format="nc"):
        """
        Wrapper method to save current data/ metadata in memory.

        Parameters
        ----------
        fname : str, optional
            File name, defaults to ''. Its folder is created if it does not exist.
        format : str, optional
            File format, defaults to 'nc'.
        """

        if not self.have_valid_state(data=True):
            return

        # set fname if not provided
        if fname == "":
            date_str = datetime.datetime.today().strftime("%Y%m%d_%H%M")
            fname = join(PROVIDENTIA_ROOT, "saved_data/PRV_{}".format(date_str))

        # remove extension if provided in fname
        if "." in fname:
            fname = fname.split(".")[0]

        # create the folder of the file if it does not exist
        folder = os.path.dirname(fname)
        if folder:
            os.makedirs(folder, exist_ok=True)

        if format in ["conf", "config", ".conf"]:
            fname = "{}.conf".format(fname)
            export_configuration(self, fname)

        elif format in ["netCDF", "netcdf", "netCDF4", "netcdf4", "nc", ".nc"]:
            fname = "{}.nc".format(fname)
            export_netcdf(self, fname)

        elif format in ["npz", ".npz", "np", ".np", "npy", ".npy", "numpy"]:
            fname = "{}.npz".format(fname)
            export_data_npz(self, fname)

        self.logger.info("Data saved to {}".format(fname))

    def data(self, format="nc"):
        """
        Wrapper method return data / metadata in specific format.

        Parameters
        ----------
        format : str, optional
            File format, defaults to 'nc'.

        Returns
        -------
        data : numpy.ndarray or xarray.Dataset
            Data returned in the requested format.
        """

        if not self.have_valid_state(data=True):
            return

        # for non-ghost, update networkspecies name
        # (e.g. ghost_btx/ghost_btx|sconcc6h6 -> ghost_btx-ghost_btx|sconcc6h6)
        # this will avoid permission denied errors
        networkspeci = self.networkspecies[0]
        if "/" in networkspeci:
            networkspeci = networkspeci.replace("/", "-")

        # set temporary fname for writing
        temporary_fname = join(
            PROVIDENTIA_ROOT, "saved_data/temp_{}".format(networkspeci)
        )

        # check if temporary fname already exists
        if os.path.isfile(temporary_fname):
            # if so, keep iterating until find fname is new
            invalid_fname = True
            dup_count = 2
            while invalid_fname:
                temporary_fname = join(
                    PROVIDENTIA_ROOT,
                    "saved_data/temp_{}_{}".format(networkspeci, dup_count),
                )
                if os.path.isfile(temporary_fname):
                    dup_count += 1
                else:
                    invalid_fname = False

        if format in ["netCDF", "netcdf", "netCDF4", "netcdf4", "nc", ".nc"]:
            data = export_netcdf(self, temporary_fname, set_in_memory=True)

        elif format in ["xr", ".xr", "xarr", "xarray", "Xarray"]:
            data = export_netcdf(self, temporary_fname, set_in_memory=True, xarray=True)

        elif format in ["npz", ".npz", "np", ".np", "npy", ".npy", "numpy"]:
            data = export_data_npz(self, temporary_fname, set_in_memory=True)

        return data

    def variable(self, var=""):
        """
        Wrapper method to return a specific data/metadata variable.

        Parameters
        ----------
        var : str, optional
            Variable name to read, defaults to ''.

        Returns
        -------
        numpy.ndarray
            Data of the requested variable. Returns None if
            variable is undefined or not available.
        """

        if not self.have_valid_state(data=True):
            return

        # if variable is undefined then print warning
        if var == "":
            msg = "Variable to read is undefined."
            show_message(self, msg)
            return
        else:
            data = self.data(format="nc")
            if var not in data.variables.keys():
                # try adding networkspeci to variable, if just have 1 networkspecies
                if len(self.networkspecies) == 1:
                    test_var = "{}_{}".format(self.networkspecies[0], var)
                    if test_var in data.variables.keys():
                        var_data = data[test_var][:]
                        return var_data
                msg = "Variable '{}' is not defined. ".format(var)
                msg += "Available variables: {}".format(data.variables.keys())
                show_message(self, msg)
            else:
                var_data = data[var][:]
                return var_data

    def load(self):
        """
        Wrapper method to load data into memory, apply initial filtering,
        and mark data as initialized.
        """

        if not self.have_valid_state(data=False):
            return

        # update filetrees
        generate_file_trees(self)

        # get valid observations in date range
        get_valid_obs_files_in_date_range(self, self.start_date, self.end_date)

        # update available models for selected fields
        get_valid_models(
            self,
            self.start_date,
            self.end_date,
            self.resolution,
            self.networkspecies
        )

        # reset configuration variables in case new data has been downloaded
        self.valid_config = self.set_config(**self.kwargs)

        # if no obs are loaded (when MODEL is active), remove observations from labels
        if not self.obs_active:
            self.data_labels = list(self.experiments.values())
            self.data_labels_raw = list(self.experiments.keys())
        else:
            self.data_labels = [self.observations_data_label] + list(
                self.experiments.values()
            )
            self.data_labels_raw = [self.observations_data_label] + list(
                self.experiments.keys()
            )
        self.networkspecies = [
            "{}|{}".format(network, speci)
            for network, speci in zip(self.network, self.species)
        ]

        # read data
        self.read()
        if self.invalid_read:
            self.logger.error("Error: No valid data to read.")
            # if data is invalid, do not show 'Error: Data has not been loaded. Use the load() method'
            self.warning_to_load = False
            return

        # filter
        self.reset(initialise=True)

        # set variable to know if data is in intial state or not
        self.initialised = True

    def have_valid_state(self, data):
        """
        Helper method for determining if a valid .conf file has been read and, with data,
        if data has been loaded, logging an error otherwise.

        Parameters
        ----------
        data : bool
            Whether data must have been loaded too

        Returns
        -------
        bool
            True if the state is valid, False otherwise.
        """

        if not self.valid_config:
            self.logger.error(
                "Error: A valid configuration file has not been read. Please reinitialise your Providentia object with a valid file: prv.Providentia('filename.conf')"
            )
            return False
        if data and (not hasattr(self, "data_in_memory")):
            if self.warning_to_load:
                self.logger.error(
                    "Error: Data has not been loaded. Use the load() method"
                )
            return False
        return True

    def download(self, **kwargs):
        """
        Wrapper function for initialising Download class

        Parameters
        ----------
        \\*\\*kwargs : dict
            Optional command-line arguments that override default configuration values.
        """

        if not self.have_valid_state(data=False):
            return

        from .download.download import main

        kwargs["download"] = True
        parent_kwargs = copy.deepcopy(self.kwargs)
        parent_kwargs.update(kwargs)
        main(**parent_kwargs)

    def dashboard(self, **kwargs):
        """
        Wrapper function for initialising Dashboard class

        Parameters
        ----------
        \\*\\*kwargs : dict
            Optional command-line arguments that override default configuration values.
        """

        from .dashboard.dashboard import main

        kwargs["dashboard"] = True
        parent_kwargs = copy.deepcopy(self.kwargs)
        parent_kwargs.update(kwargs)
        main(**parent_kwargs)

    def interpolate(self, **kwargs):
        """
        Wrapper function for initialising Interpolation class

        Parameters
        ----------
        \\*\\*kwargs : dict
            Optional command-line arguments that override default configuration values.
        """

        if not self.have_valid_state(data=False):
            return

        from .interpolation import experiment_interpolation_submission as interpolation

        kwargs["interpolation"] = True

        unique_id = f"{random.randint(0, 999999):06d}"
        kwargs["slurm_job_id"] = unique_id

        log_path = join(
            PROVIDENTIA_ROOT,
            "logs",
            "interpolation",
            "management_logs",
            f"{unique_id}.out",
        )

        # save original stdout
        orig_stdout = sys.stdout
        with open(log_path, "w") as f:
            sys.stdout = Tee(orig_stdout, f)
            try:
                # do interpolation
                parent_kwargs = copy.deepcopy(self.kwargs)
                parent_kwargs.update(kwargs)
                interpolation.main(**parent_kwargs)
            finally:
                # reset stdout
                sys.stdout = orig_stdout

        # reuse logger
        self.provconf.switch_logging()

    def report(self, **kwargs):
        """
        Wrapper function for initialising Report class

        Parameters
        ----------
        \\*\\*kwargs : dict
            Optional command-line arguments that override default configuration values.
        """

        if not self.have_valid_state(data=False):
            return

        from .report import main

        kwargs["report"] = True
        parent_kwargs = copy.deepcopy(self.kwargs)
        parent_kwargs.update(kwargs)
        main(**parent_kwargs)
