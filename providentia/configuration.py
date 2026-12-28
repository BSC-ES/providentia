""" Class that handles setting of Providentia internal variables """

import ast
import configparser
import copy
from datetime import datetime
from dateutil.relativedelta import relativedelta
import logging
import math
import os
import platform
import sys

import numpy as np
import yaml

from providentia.auxiliar import (
    CURRENT_PATH,
    join,
    load_ghost_modules,
    load_species_reference,
    get_machine,
    resolve_plots_or_preset,
)
from providentia.read_aux import apply_ghost_version_fields, check_for_ghost, get_default_qa
from providentia.statistics import get_z_statistic_info
from providentia.warnings_prv import show_message

# get current path and providentia root path
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
data_paths = yaml.safe_load(open(join(PROVIDENTIA_ROOT, "settings", "data_paths.yaml")))
defaults = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "internal", "defaults.yaml"))
)
multispecies_map = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "multispecies_shortcuts.yaml"))
)
interp_models = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "interp_models.yaml"))
)
modes = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "internal", "modes.yaml"))
)
wildcard = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "internal", "wildcard.yaml"))
)
available_inputs = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "available_inputs.yaml"))
)
init = yaml.safe_load(open(join(PROVIDENTIA_ROOT, "settings", "internal", "init.yaml")))
# named presets a single "report_plots" or "dashboard_plots" entry can refer
# to (see Report.run() and check_validity()'s "dashboard_plots" handling)
report_plots_presets = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings", "report_plots.yaml"))
)
# valid base plot types, checked against a single "dashboard_plots" entry
# before treating it as a preset name above - a real plot type wins as
# itself even if a preset happens to share its name (see resolve_plots_or_preset())
known_plot_types = set(available_inputs["available_matplotlib_plots"])
actris_standard_metadata = yaml.safe_load(
    open(
        join(
            PROVIDENTIA_ROOT, "settings", "internal", "actris", "standard_metadata.yaml"
        )
    )
)

# set current MACHINE
MACHINE = get_machine()


def get_data_path(machine, path_key):
    """
    Get a root data path for a machine from settings/data_paths.yaml.

    Parameters
    ----------
    machine : str
        Machine name as defined in data_paths.yaml (e.g. "local", "mn5")
    path_key : str
        One of "ghost_root", "nonghost_root", "mod_root", "mod_to_interp_root"

    Returns
    -------
    str
        Path with "~" expanded, or "" if the path is undefined for that machine
    """

    path = data_paths[machine][path_key]
    if path == "":
        return path

    return os.path.expanduser(path[0]) + path[1:]


def parse_path(dir, f):
    if os.path.isabs(f):
        return f
    else:
        return join(dir, f)


class ProvConfiguration:
    """
    Class that handles setting of Providentia internal variables,
    mixing defaults, command line and configuration variables.
    """

    def __init__(self, read_instance, **kwargs):
        """
        Sets Providentia default variables, overrides them
        with command-line arguments and validates parameters.

        Parameters
        ----------
        read_instance : object
            Stores the instance of the current mode being used, such as
            'dashboard', 'download', 'report' or 'interpolation'.
        **kwargs : dict
            Additional configuration parameters, provided via
            command-line arguments.
        """

        self.read_instance = read_instance

        # names given on the command line (or as library keywords), which win over the
        # configuration file when it gives the same field under another name
        self.commandline_fields = set(kwargs)

        # set the parameters required at the initisialization
        self.required_init = init["required_init"] 

        for k, val in self.required_init.items():
            val = kwargs.get(k, val)
            setattr(self.read_instance, k, self.parse_parameter(k, val))

        # set mode, library mode preferably
        active_modes = list(set(modes) & set(kwargs))

        if len(active_modes) == 1:
            self.read_instance.mode = active_modes[0]
        else:
            non_library = [m for m in active_modes if m not in "library"]
            self.read_instance.mode = non_library[0]

        # initialise command line values or empty values in empty_init, otherwise
        self.init = init["empty_init"]
        self.init.update(self.required_init)
        self.init.update(available_inputs)

        # direct output to filescreen before parsing the rest of values, so errors
        # found while parsing command line values can be logged (only needs mode and logfile)
        self.read_instance.logfile = self.parse_parameter(
            "logfile", kwargs.get("logfile", self.init["logfile"])
        )
        self.switch_logging()

        for k, val in self.init.items():
            val = kwargs.get(k, val)
            setattr(self.read_instance, k, self.parse_parameter(k, val))

        # set default values of the current mode
        # (dashboard and library can be launched without configuration file)
        self.read_instance.default_values = (
            defaults["no_conf"]
            if self.read_instance.mode in ["dashboard", "library"]
            and self.read_instance.config == ""
            else defaults[self.read_instance.mode]
        )

        # for any passed command line arguments not in default Providentia variables, now set them to self
        for kwarg in kwargs:
            if kwarg not in self.init:
                # do not set section or subsection arguments if not in library mode
                if (self.read_instance.mode != "library") & (
                    kwarg in ["section", "subsection"]
                ):
                    continue
                # set argument
                val = kwargs.get(kwarg, val)
                setattr(self.read_instance, kwarg, self.parse_parameter(kwarg, val))

    def species_from_keys(self, speci):
        """
        Turn the GHOST keys in a species of a conf (e.g. NO2, AOD_550nm) into their species
        names (sconcno2, od550aero), also in both parts of a pair of species to interpolate
        between (e.g. O3@T2); species names and other names (e.g. ACTRIS names, wildcards) are
        kept as they are. Keys are matched keeping their case, as CO and Co are different
        species.

        Parameters
        ----------
        speci : str
            Species as written in the conf

        Returns
        -------
        str
            Species with each key replaced by its species name
        """

        species_by_key = {
            fields["ghost_key"]: speci_name
            for speci_name, fields in self.read_instance.species_reference.items()
        }
        return "@".join(species_by_key.get(part, part) for part in speci.split("@"))

    def parse_parameter(self, key, value, deactivate_warning=False):
        """
        Standardises and transforms Providentia configuration values.

        Parameters
        ----------
        key : str
            Name of the configuration parameter to parse.
        value : any
            Value of the parameter to parse.
        deactivate_warning : bool, optional
            If True, suppresses user-facing warnings.

        Returns
        -------
        parsed_value : any
            The validated and standardized parameter value, returned as a
            string, list, dict or default if unspecified.
        """

        # make sure we don't pass strings instead of booleans for true and false
        if str(value).lower() == "true":
            value = True
        elif str(value).lower() == "false":
            value = False

        # check wildcard '*'
        elif value == "*" and key not in wildcard[self.read_instance.mode]:
            error = f"Error: The wildcard ('*') in the '{key}' parameter is not allowed for the '{self.read_instance.mode}' mode."
            self.read_instance.logger.error(error)
            sys.exit(1)

        elif value != "*" and "*" in [item.strip() for item in str(value).split(",")]:
            error = f"Error: The wildcard ('*') in the '{key}' parameter cannot be combined with other values. Use '*' on its own or remove it from the list."
            self.read_instance.logger.error(error)
            sys.exit(1)

        # throw an error if default keyword is passed
        elif value == "default":
            error = f"Error: 'default' was detected in '{key}'. 'default' is no longer an allowed keyword."
            self.read_instance.logger.error(error)
            sys.exit(1)

        # parse config file name
        if key == "conf":
            if value != "":
                self.read_instance.config = value
            return ""

        elif key == "config":
            if hasattr(self.read_instance, "config"):
                if self.read_instance.config != "":
                    return self.read_instance.config
                else:
                    return value
            else:
                return value
            
        elif key == "config_dir":
            if  os.path.isabs(value):
                return value
            else:
                return join(PROVIDENTIA_ROOT, value)

        elif key == "operating_system":
            # get operating system
            operating_system = platform.system()
            if operating_system == "Darwin":
                operating_system = "Mac"
            elif operating_system == "Linux":
                operating_system = "Linux"
            elif operating_system in ["Windows", "MINGW32_NT", "MINGW64_NT"]:
                operating_system = "Windows"
            else:
                error = "Error: The OS cannot be detected."
                self.read_instance.logger.error(error)
                sys.exit(1)
            return operating_system

        elif key == "machine":
            # set filetree type
            if MACHINE in ["mn5", "nord4"]:
                self.read_instance.filetree_type = "remote"
            else:
                self.read_instance.filetree_type = "local"
            return MACHINE

        elif key == "available_cpus":
            # get available N CPUs
            if MACHINE in ["mn5", "nord4"]:
                # handle cases where are testing briefly on login nodes (1 cpu capped)
                try:
                    return int(os.getenv("SLURM_CPUS_PER_TASK"))
                except:
                    return 1
            else:
                if self.read_instance.operating_system == "Linux":
                    return len(os.sched_getaffinity(0))
                else:
                    return os.cpu_count()

        elif key == "cartopy_data_dir":
            # set cartopy data directory (needed on nord4/MN5 as has no external
            # internet connection)
            if MACHINE in ["nord4", "mn5"]:
                return "/gpfs/projects/bsc32/software/rhel/9.2/software/Cartopy/0.23.0-foss-2023b-Python-3.11.5/lib/python3.11/site-packages/cartopy/data"
            # on all other machines pull from internet

        elif key == "n_cpus":
            # define number of CPUs to process on (leave empty to automatically
            # utilise all available CPUs) NOTE: if this value is set higher than the
            # actual number of CPUs available, then the max number of CPUs is used.
            if (value == "") or (int(value) > self.read_instance.available_cpus):
                return self.read_instance.available_cpus
            else:
                return math.ceil(float(value))

        elif key == "ghost_root":
            # define GHOST observational root data directory (if undefined it is
            # automatically taken from the BSC machine the tool is ran on)

            # set default if left undefined
            if value == "":
                return get_data_path(MACHINE, "ghost_root")

        elif key == "nonghost_root":
            # define non-GHOST observational root data directory (if undefined it is
            # automatically taken from the BSC machine the tool is ran on)

            # set default if left undefined
            if value == "":
                return get_data_path(MACHINE, "nonghost_root")

        elif key == "mod_root":
            # define model root data directory
            # set model root data directory if left undefined
            if value == "":
                return get_data_path(MACHINE, "mod_root")

        elif key == "mod_to_interp_root":
            # define model root data directory
            # set model root data directory if left undefined
            if value == "":
                return get_data_path(MACHINE, "mod_to_interp_root")

        elif key == "ghost_version":
            # parse GHOST version

            # get ghost_version list: only the folders with GHOST standards, as a folder can hold
            # other files of a version (e.g. 2.0 has only parameters.py, read for the species)
            ghost_standards_path = join(CURRENT_PATH, "dependencies", "GHOST_standards")
            self.read_instance.possible_ghost_versions = [
                version
                for version in os.listdir(ghost_standards_path)
                if os.path.exists(join(ghost_standards_path, version, "GHOST_standards.py"))
            ]

            # stop on a version without GHOST standards, which would fail when importing them
            # (as a string, as confs give 1.5 or 1.6 as numbers, see load_conf)
            value = str(value)
            if value not in self.read_instance.possible_ghost_versions:
                valid_versions = sorted(
                    self.read_instance.possible_ghost_versions,
                    key=lambda version: [int(part) for part in version.split(".")],
                )
                error = (f"Error: ghost_version '{value}' is not valid. "
                         f"It must be one of: {', '.join(valid_versions)}.")
                print(error)
                sys.exit(1)

            # species, with their matrix, units and limits, from the species reference of
            # Providentia (GHOST 1.6), whatever the GHOST version; loaded before the standards of
            # the selected version, as it imports GHOST 1.6 as GHOST_standards, which the selected
            # version then replaces for the modules that import it later
            self.read_instance.species_reference = load_species_reference()

            # import GHOST standards
            sys.path = [
                path for path in sys.path if "dependencies/GHOST_standards/" not in path
            ]
            sys.path.insert(
                1, join(CURRENT_PATH, "dependencies/GHOST_standards/{}".format(value))
            )
            if "GHOST_standards" in sys.modules:
                del sys.modules["GHOST_standards"]
            from GHOST_standards import standard_parameters
            from GHOST_standards import get_standard_metadata
            from GHOST_standards import standard_data_flag_name_to_data_flag_code
            from GHOST_standards import standard_QA_name_to_QA_code
            from GHOST_standards import standard_networks
            from GHOST_standards import standard_temporal_resolutions

            # get GHOST networks
            self.read_instance.ghost_available_networks = list(standard_networks.keys())

            # get EBAS_network_priorities (v1.5 onwards)
            if value not in ["1.2", "1.3", "1.3.1", "1.3.2", "1.3.3", "1.4"]:
                # EBAS network priorities
                from GHOST_standards import EBAS_network_priorities

                self.read_instance.ghost_available_networks += EBAS_network_priorities

            # add regional ISD networks
            if "NOAA_ISD" in self.read_instance.ghost_available_networks:
                ISD_regional_networks = ["NOAA_ISD_EU", "NOAA_ISD_IP", "NOAA_ISD_NA"]
                self.read_instance.ghost_available_networks += ISD_regional_networks

            # get GHOST resolutions
            self.read_instance.ghost_available_resolutions = [
                resolution_dict["temporal_resolution_path"]
                for resolution_dict in standard_temporal_resolutions.values()
            ]

            # standard parameters of this GHOST version, with BSC standard parameter names as keys
            # (rather than GHOST), only for the fields of its own observations (see
            # apply_ghost_version_fields in read_aux.py)
            self.read_instance.ghost_parameter_dictionary = {
                param_dict["bsc_parameter_name"]: param_dict
                for param_dict in standard_parameters.values()
            }

            # a copy of the species reference, as its fields are replaced by those of the GHOST
            # version for GHOST observations, and its limits can be changed
            self.read_instance.parameter_dictionary = copy.deepcopy(
                self.read_instance.species_reference
            )

            # get available species
            self.read_instance.available_species = list(
                self.read_instance.parameter_dictionary.keys()
            )

            # get standard metadata dictionary
            self.read_instance.standard_metadata = get_standard_metadata(
                {"standard_units": "", "units_quantity": ""}
            )

            # add ACTRIS variables to standard metadata
            for actris_dict in actris_standard_metadata.values():
                if actris_dict["data_type"] == "object":
                    actris_dict["data_type"] = object
            self.read_instance.standard_metadata.update(actris_standard_metadata)

            # set standard data flags
            self.read_instance.standard_data_flag_name_to_data_flag_code = (
                standard_data_flag_name_to_data_flag_code
            )
            self.read_instance.standard_QA_name_to_QA_code = standard_QA_name_to_QA_code

            return str(value)

        elif key in ["network", "observations", "observation", "framework", "species", "domain"]:
            # parse a comma-separated list

            if isinstance(value, str):
                # treat leaving the field blank as default
                if value == "":
                    return self.init[key]
                # parse multiple values (GHOST keys in species, e.g. NO2, are turned into
                # species names in check_validity, once the observations are known)
                values = [item.strip() for item in value.split(",")]
                return values

        elif key in ["resolution", "model_resolution"]:
            # parse resolution

            if isinstance(value, str):
                # treat leaving the field blank as default
                if value == "":
                    return self.init[key]
                # parse multiple resolutions only in interpolation and download
                if self.read_instance.mode in ["interpolation", "download"]:
                    return [res.strip() for res in value.split(",")]
                else:
                    return value.strip()

        elif key in ["end_date", "start_date"]:
            # parse date

            if (isinstance(value, str)) or (isinstance(value, int)):
                # treat leaving the field blank as default
                if value == "":
                    return self.init[key]
                # throw error if date is empty str
                value = str(value)
                return value.strip()

        elif key == "qa":
            # parse qa

            # initialize qa additional lists for (v1.3.2 and backwards)
            self.read_instance.default_qa_standard = []
            self.read_instance.default_qa_non_negative = []
            
            # set default qa codes (can differ per GHOST version)
            if self.read_instance.ghost_version not in ['1.2', '1.3', '1.3.1', '1.3.2']:
                from GHOST_standards import providentia_defaults

                # in the dashboard, the defaults are those of the networks ticked in its menu,
                # which are only read (network) when READ is clicked
                networks = getattr(self.read_instance, "selected_observations", self.read_instance.network)
                if "actris/actris" in networks:
                    defaults = {
                        "flag": [],
                        "qa_standard": ["Invalid Data Provider Flags - GHOST Decreed"],
                        "qa_non_negative": ["Invalid Data Provider Flags - GHOST Decreed"],
                    }
                else:
                    defaults = providentia_defaults

                self.read_instance.default_qa_standard = [
                    self.read_instance.standard_QA_name_to_QA_code[qa_name]
                    for qa_name in defaults["qa_standard"]
                ]
                self.read_instance.default_qa_non_negative = [
                    self.read_instance.standard_QA_name_to_QA_code[qa_name]
                    for qa_name in defaults["qa_non_negative"]
                ]

                # if not None then set QA by that given
                if value is not None:
                    # if conf has only 1 QA
                    if isinstance(value, int):
                        value = [value]
                    # empty string
                    elif value == "":
                        value = []
                    # if the QAs are written with their names
                    elif isinstance(value, str):
                        value = sorted(
                            [
                                self.read_instance.standard_QA_name_to_QA_code[q.strip()]
                                for q in value.split(",")
                            ]
                        )
                    # list of integer codes
                    else:
                        value = sorted(list(value))
                    # if we have an ACTRIS network, keep only qa that can be applied
                    if "actris/actris" in self.read_instance.network:
                        value = [val for val in value if val in [6, 7]]
                    return value
                # otherwise, set default QA per species (set later)
                else:
                    # set qa to be empty dict (to be later filled)
                    return {}

        elif key == "flags":
            # parse flags
            if self.read_instance.ghost_version not in ['1.2', '1.3', '1.3.1', '1.3.2']:

                from GHOST_standards import providentia_defaults

                # in the dashboard, the defaults are those of the networks ticked in its menu,
                # which are only read (network) when READ is clicked
                networks = getattr(self.read_instance, "selected_observations", self.read_instance.network)
                if "actris/actris" in networks:
                    defaults = {
                        "flag": [],
                        "qa_standard": ["Invalid Data Provider Flags - GHOST Decreed"],
                        "qa_non_negative": ["Invalid Data Provider Flags - GHOST Decreed"],
                    }
                else:
                    defaults = providentia_defaults

                # if not None then set flags by that given
                if value is not None:
                    # if conf has only one flag
                    if isinstance(value, int):
                        return [value]
                    # empty string
                    elif value == "":
                        return []
                    # if the flags are written with their names
                    elif isinstance(value, str):
                        return sorted(
                            [
                                self.read_instance.standard_data_flag_name_to_data_flag_code[
                                    f.strip()
                                ]
                                for f in value.split(",")
                            ]
                        )
                    # list of integer codes
                    else:
                        return sorted(list(value))
                # otherwise, set default flags
                else:
                    return sorted(
                        [
                            self.read_instance.standard_data_flag_name_to_data_flag_code[
                                flag_name
                            ]
                            for flag_name in defaults["flag"]
                        ]
                    )

        elif key in ["add_qa", "subtract_qa"]:
            # parse add/subtract qa

            # if not None then set QA by that given
            if value is not None:
                # if conf has only one QA
                if isinstance(value, int):
                    return [value]
                # empty string
                elif value == "":
                    return []
                # if the QAs are written with their names
                elif isinstance(value, str):
                    return sorted(
                        [
                            self.read_instance.standard_QA_name_to_QA_code[q.strip()]
                            for q in value.split(",")
                        ]
                    )
                # list of integer codes
                else:
                    return sorted(list(value))
            # otherwise, return empty list
            else:
                return []

        elif key in ["add_flags", "subtract_flags"]:
            # parse add/subtract flags

            # if not None then set flags by that given
            if value is not None:
                # if conf has only one flag
                if isinstance(value, int):
                    return [value]
                # empty string
                elif value == "":
                    return []
                # if the flags are written with their names
                elif isinstance(value, str):
                    # check if all the flags appear in the GHOST_standards of the current version
                    for flag in value.split(","):
                        if (
                            flag.strip()
                            not in self.read_instance.standard_data_flag_name_to_data_flag_code
                        ):
                            error = f"Error: Flag '{flag}' not in this GHOST version ({self.read_instance.ghost_version})."
                            self.read_instance.logger.error(error)
                            sys.exit(1)
                    return sorted(
                        [
                            self.read_instance.standard_data_flag_name_to_data_flag_code[
                                f.strip()
                            ]
                            for f in value.split(",")
                        ]
                    )
                # list of integer codes
                else:
                    return sorted(list(value))
            # otherwise, return empty list
            else:
                return []

        elif key == "ensemble":
            # parse ensemble

            if value is not None:
                # treat leaving the field blank as default
                if value == "":
                    return self.init[key]

                # split list, if only one ensemble, then creates list of one element
                ensemble_opts = []
                for opt in str(value).split(","):
                    # strip opt
                    opt = opt.strip()
                    # if it is a number, then make it 3 digits, if not it stays as it is
                    if opt.isdigit():
                        opt = opt.zfill(3)
                    # check that it does not start with stat
                    elif opt.startswith("stat"):
                        error = (
                            "Error: 'ensemble' cannot start with 'stat'.\n"
                            "For ensemble statistics, simply define them based on the stat name provided in the filename, such as:\n"
                            "   · 'av' for ensemble average\n"
                            "   · 'av_an' for ensemble analysis average"
                        )
                        self.read_instance.logger.error(error)
                        sys.exit(1)

                    ensemble_opts.append(opt)

                return ensemble_opts
            else:
                return []

        elif key == "forecast":
            # parse forecast

            if isinstance(value, str):
                # parse multiple forecast variables
                if "," in value:
                    return [fct.strip().lower() for fct in value.split(",")]
                else:
                    return [value.strip().lower()]

        elif key == "map_grid_forecast_lead_days":
            # parse lead days averaged on the map grid, given as numbers or
            # forecast days (e.g. '2, 4' or 'day2, day4'). Numbers arrive as int or tuple,
            # as .conf values are evaluated when read, or as a list in library mode
            if isinstance(value, (list, tuple)):
                value = ",".join(str(lead_day) for lead_day in value)
            value = str(value).strip()

            # treat leaving the field blank as default (all loaded lead days)
            if value == "":
                return []

            lead_days = []
            for lead_day in value.split(","):
                lead_day = lead_day.strip().lower().removeprefix("day")
                if (not lead_day.isdigit()) or (int(lead_day) == 0):
                    error = (
                        f"Error: '{value}' is not valid for 'map_grid_forecast_lead_days'. "
                        "Give lead days as numbers or forecast days, e.g. '2, 4' or 'day2, day4'. "
                        "Lead days start at 1, so 0 is not accepted."
                    )
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                lead_days.append(int(lead_day))

            return sorted(set(lead_days))

        elif key in ["experiments", "experiment", "model", "models"]:
            # parse models

            if isinstance(value, str):
                # empty string
                if value == "":
                    self.read_instance.alias = []
                    return []
                # split models
                else:
                    # have alternative model names for the legend, then parse them?
                    if ("(" in value) & (")" in value):
                        mods = [
                            mod.strip()
                            for mod in value.split("(")[0].strip().split(",")
                        ]
                        self.read_instance.alias = [
                            mod_legend.strip()
                            for mod_legend in value.split("(")[1]
                            .split(")")[0]
                            .strip()
                            .split(",")
                        ]
                    # otherwise set legend names as given model names in full
                    else:
                        mods = [mod.strip() for mod in value.split(",")]
                        self.read_instance.alias = []

                    return mods
            # lists have no legend names in brackets (e.g. passed as argument from the library)
            else:
                self.read_instance.alias = []

        elif key == "map_extent":
            # parse map extent

            # map_extent empty?
            if not value:
                # if dashboard, if map extent not defined then fix to global default extent
                if self.read_instance.mode not in ["report", "library"]:
                    return [-180, 180, -90, 90]
            # otherwise parse it
            else:
                if isinstance(value, str):
                    return [float(c.strip()) for c in value.split(",")]

        elif key == "filter_species":
            # parse filter species

            # per networkspecies to filter by, save in dict as networkspecies:[lower_limit, upper_limit]
            if isinstance(value, str):
                # strip all whitespace
                value_strip = "".join(value.split())

                # return empty dict if empty str
                if value_strip == "":
                    return {}
                else:
                    # split per networkspecies
                    networkspecies_split = value_strip.split("),")

                    # iterate through networkspecies, saving list of limits per networkspecies
                    filter_networkspecies_dict = {}
                    for networkspeci_split in networkspecies_split:
                        networkspeci_split_2 = networkspeci_split.split("(")

                        # get networkspeci (a species written with its GHOST key, e.g. EBAS:NO2,
                        # is turned into its species name in check_validity, once the
                        # observations are known)
                        networkspeci = "|".join(networkspeci_split_2[0].split(":"))

                        # get lower and upper limits
                        networkspeci_split_3 = networkspeci_split_2[1].split(",")
                        lower_limit = networkspeci_split_3[0]

                        # if it has fill value
                        if len(networkspeci_split_3) > 2:
                            upper_limit = networkspeci_split_3[1]
                            filter_species_fill_value = float(
                                networkspeci_split_3[2].replace(")", "")
                            )
                        # only bounds, fill value will be nan
                        else:
                            upper_limit = networkspeci_split_3[1].replace(")", "")
                            filter_species_fill_value = np.nan

                        # save limits per networkspecies
                        if networkspeci in filter_networkspecies_dict:
                            filter_networkspecies_dict[networkspeci].append(
                                [lower_limit, upper_limit, filter_species_fill_value]
                            )
                        else:
                            filter_networkspecies_dict[networkspeci] = [
                                [lower_limit, upper_limit, filter_species_fill_value]
                            ]

                    return filter_networkspecies_dict

        elif key == "lower_bound":
            # parse lower_bound

            # if not None then set lower_bound by that given
            # make sure it is a list of values
            if value is not None:
                if value == "":
                    return []
                elif isinstance(value, str):
                    return [np.float32(c.strip()) for c in value.split(",")]
                elif (isinstance(value, int)) or (isinstance(value, float)):
                    return [value]
                # otherwise must be a already a list of values
                else:
                    return value
            # lower_bound empty?
            # then set lower bound using GHOST extreme lower limit for all species in memory (set later)
            else:
                return {}

        elif key == "upper_bound":
            # parse upper bound

            # if not None then set upper_bound by that given
            # make sure it is a list of values
            if value is not None:
                if value == "":
                    return []
                elif isinstance(value, str):
                    return [np.float32(c.strip()) for c in value.split(",")]
                elif (isinstance(value, int)) or (isinstance(value, float)):
                    return [value]
                # otherwise must be a already a list of values
                else:
                    return value
            # upper_bound empty?
            # then set upper bound using GHOST extreme upper limit for all species in memory (set later)
            else:
                return {}

        # "active_dashboard_plots"/"report_type" are deprecated aliases
        # (settings/internal/init.yaml) - parsed the same as what they alias
        elif key in (
            "dashboard_plots",
            "active_dashboard_plots",
            "report_plots",
            "report_type",
            "plots",
        ):
            # parse plot type list

            if isinstance(value, str):
                # parse multiple plot types
                if "," in value:
                    return [plot.strip() for plot in value.split(",")]
                else:
                    return [value.strip()]
            elif isinstance(value, tuple):
                return [str(val) for val in value]

        elif key == "resampling_resolution":
            # parse resampling resolution

            if isinstance(value, str):
                return value.strip()
            else:
                return str(value)

        elif key == "calibration_factor":
            # parse calibration factor

            if isinstance(value, (str)):
                # convert to string if not
                if np.issubdtype(type(value), np.number):
                    value = str(value)

                # strip all whitespace
                if "," in value:
                    return [
                        calibration_factor.strip()
                        for calibration_factor in value.split(",")
                    ]
                else:
                    return [value.strip()]

        elif key == "dl_timeout":
            if value is not None:
                return float(value)

        elif key == 'station_order':
            # parse station order

            if isinstance(value, str):

                # get station order variable                 
                station_order_split = value.split("||")
                station_order = station_order_split[0].strip()

                # get station order direction
                if len(station_order_split) > 1:
                    self.read_instance.station_order_direction = station_order_split[1].strip()
                    if self.read_instance.station_order_direction in ["d","desc","des","descending"]:
                        self.read_instance.station_order_direction = "descending"
                    elif self.read_instance.station_order_direction in ["a","asc","ascending"]:
                         self.read_instance.station_order_direction = "ascending"
                    else:
                        error = ( 
                           "Error: station_order direction '{}' is not valid.".format(
                           self.read_instance.station_order_direction 
                           )
                        )
                        self.read_instance.logger.error(error)
                        sys.exit(1)
                else:
                    self.read_instance.station_order_direction = "ascending"

                return station_order

        elif key == 'station_cap':
            # parse station cap

            if (isinstance(value, float)) or ((isinstance(value, str))):
                try:
                    value = int(value)
                except:
                    error = ( 
                            "Error: station_cap '{}' is not valid. It must be an integer.".format(
                            value
                            )
                        )
                    self.read_instance.logger.error(error)
                    sys.exit(1)


        # if no special parsing treatment for variable, simply return value
        return value

    def decompose_models(self, deactivate_warning):
        """
        Splits each model in `experiments` into components
        (model ID, domain, ensemble, forecast) and validates consistency.

        Parameters
        ----------
        deactivate_warning : bool
            If True, suppresses user-facing warnings.
        """

        # the conf can carry the interpolation mode in a '::' tag (e.g. 'mod-eu-000::gridded'),
        # it is taken off before splitting and re-attached once the final model str is built
        model_types = []
        untagged_models = []
        for mod in self.read_instance.experiments:
            mod_untagged, _, mod_type = mod.rpartition("::")
            if not mod_untagged:
                mod_untagged, mod_type = mod, ""
            elif mod_type not in ["interpolated", "gridded"]:
                error = (f"Invalid interpolation mode '{mod_type}' for model {mod}. "
                         "Valid modes are 'interpolated' and 'gridded'.")
                self.read_instance.logger.error(error)
                sys.exit(1)
            untagged_models.append(mod_untagged)
            model_types.append(mod_type)

        # get separated model parts list
        split_models = [mod.split("-") for mod in untagged_models]

        # get default ensemble
        default_ensemble = self.read_instance.default_values["ensemble"]

        # get original domain, ensemble and forecast as passed in the configuration file
        config_domain = copy.deepcopy(self.read_instance.domain)
        config_ensemble = copy.deepcopy(self.read_instance.ensemble)
        config_forecast = copy.deepcopy(self.read_instance.forecast)

        # ignore the models if user wants to download observations
        if (
            self.read_instance.dl_mode == "obs"
            and self.read_instance.mode == "download"
        ):
            return

        if self.read_instance.experiments and self.read_instance.mode == "download":
            # set model to be non-interpolated if there is no network
            if not self.read_instance.network:
                self.read_instance.dl_interpolated = False
                msg = "Models detected but no network specified, proceeding to download non-interpolated model output."
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

            # set mod mode directly if download is done from storage5
            elif self.read_instance.machine == "storage5":
                self.read_instance.dl_interpolated = False
                msg = "Transfer mode detected, proceding to copy non-interpolated model output."
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

            # if there's models, ask the user whether they want interpolated or non-interpolated
            if not isinstance(self.read_instance.dl_interpolated, bool):
                while True:
                    interpolated = input(
                        "\nModel data was detected in the configuration file. Do you want to download the interpolated version? (Otherwise, the non-interpolated model data will be downloaded) ([y]/n): "
                    ).lower()
                    if interpolated in ["", "y", "n"]:
                        break
                # set the interpolated parameter
                self.read_instance.dl_interpolated = interpolated in ["", "y"]

        # get function for checking formating of model for current mode
        # if the current mode is interpolation or the model wanted to be downloaded is not interpolated
        if self.read_instance.mode == "interpolation" or (
            self.read_instance.mode == "download"
            and self.read_instance.dl_interpolated is False
        ):
            check_model_func = self.check_model_interpolation
        elif self.read_instance.mode == "download":
            check_model_func = self.check_model_download
        else:
            check_model_func = self.check_model

        # initialise lists to store models / aliases/ domain / ensemble / forecast to update class variables
        models = []
        aliases = []
        domains = []
        ensembles = []
        forecasts = []
        # forecast options set in the model field per model, for interpolated and gridded versions
        model_forecasts = {}

        # throw error if an alias contains the words used in data labels to find forecast options
        # and gridded models (e.g. 'fc-daily', 'fc-day3', 'fc (gridded)'), as they would be taken as such
        for alias in self.read_instance.alias:
            forbidden_words = [
                word for word in ["-daily", "-combined", "-day", "gridded"] if word in alias
            ]
            if forbidden_words:
                error = f"Error: Model alias '{alias}' cannot contain {' or '.join(forbidden_words)}, "
                error += "as these words mark forecast options and gridded models in data labels."
                self.read_instance.logger.error(error)
                sys.exit(1)

        # iterate through each model string
        for mod_ii, split_model in enumerate(split_models):
            # if model is composed by more than 4 parts, exit
            if len(split_model) > 4:
                error = "Invalid model format, models have to consist of four elements maximum."
                self.read_instance.logger.error(error)
                sys.exit(1)

            # set alias if have one
            if mod_ii < len(self.read_instance.alias):
                alias = self.read_instance.alias[mod_ii]
            else:
                alias = None

            # initialise modID, domain, ensemble and forecast for the model
            mod_id = None
            mod_dom = None
            mod_ens = None
            mod_fct = None

            # iterate through model parts and come up with list of models,
            # using information from each of domain, ensemble, forecast fields when not in models field,
            # otherwise default values are used
            for model_part_ii, model_part in enumerate(split_model):
                # have modID part?
                if model_part_ii == 0:
                    mod_id = copy.deepcopy(model_part)

                # have domain part?
                elif model_part in self.read_instance.available_domains:
                    mod_dom = copy.deepcopy(model_part)

                # have forecast part?
                elif (
                    ("day" in model_part)
                    or ("daily" in model_part)
                    or ("combined" in model_part)
                ):
                    mod_fct = model_part.strip().lower()

                # have ensemble part?
                else:
                    mod_ens = copy.deepcopy(model_part)
                    # if it is a number, then make it 3 digits, if not it stays as it is
                    if mod_ens.isdigit():
                        mod_ens = mod_ens.strip().zfill(3)
                    # check that it does not start with stat
                    elif mod_ens.startswith("stat"):
                        error = (
                            f"Error: 'ensemble' {mod_ens} cannot start with 'stat'.\n"
                            "For ensemble statistics, simply define them based on the stat name provided in the filename, such as:\n"
                            "   · 'av' for ensemble average\n"
                            "   · 'av_an' for ensemble analysis average"
                        )
                        self.read_instance.logger.error(error)
                        sys.exit(1)

            # throw error if domain has been defined in both domain and model fields
            if (mod_dom) and (config_domain):
                error = f"Error: Unable to set domain(s) as {', '.join(config_domain)} because the "
                error += f"model {self.read_instance.experiments[mod_ii]} already contains information about the domain."
                self.read_instance.logger.error(error)
                sys.exit(1)
            # elif if have domain information from model field, then use that
            elif mod_dom:
                dom = [mod_dom]
            # elif if have domain information from domain field, then use that
            elif config_domain:
                dom = copy.deepcopy(config_domain)
            # else no information for domain from domain or model fields, then set default value
            else:
                dom = copy.deepcopy(self.read_instance.available_domains)

            # throw error if ensemble has been defined in both ensemble and model fields
            if (mod_ens) and (config_ensemble):
                error = f"Error: Unable to set 'ensemble' as {', '.join(config_ensemble)} because the "
                error += f"model {self.read_instance.experiments[mod_ii]} already contains information about the ensemble."
                self.read_instance.logger.error(error)
                sys.exit(1)
            # elif if have ensemble information from model field, then use that
            elif mod_ens:
                ens = [mod_ens]
            # elif if have ensemble information from ensemble field, then use that
            elif config_ensemble:
                ens = copy.deepcopy(config_ensemble)
            # else no information for ensemble from ensemble or model fields, then set default value
            else:
                ens = copy.deepcopy(default_ensemble)

            # throw error if forecast has been defined in both forecast and model fields
            if (mod_fct) and (config_forecast):
                error = f"Error: Unable to set 'forecast' as {', '.join(config_forecast)} because the "
                error += f"model {self.read_instance.experiments[mod_ii]} already contains information about the forecast."
                self.read_instance.logger.error(error)
                sys.exit(1)
            # elif if have forecast information from model field, then use that
            elif mod_fct:
                fct = [mod_fct]
            # elif if have forecast information from forecast field, then use that
            elif config_forecast:
                fct = copy.deepcopy(config_forecast)
            # else no information for forecast from forecast or model fields, then set default value (None)
            else:
                fct = [None]

            # iterate through combinations of all modIDs, domain, ensemble and forecast and put together model str
            if mod_id is not None:
                for d in dom:
                    for e in ens:
                        # set model str
                        model = "{}-{}-{}".format(mod_id, d, e)

                        # check model validity
                        altered_models = check_model_func(model, deactivate_warning)

                        # iterate through returned models and re-split model
                        for altered_model in altered_models:
                            altered_model_split = altered_model.split("-")

                            # determine if have just modID or also domain and ensemble
                            mod_id_alt = altered_model_split[0]
                            if len(altered_model_split) == 1:
                                d_alt = None
                                e_alt = None
                            else:
                                d_alt = altered_model_split[1]
                                e_alt = altered_model_split[2]

                            # iterate through forecast and set final model str
                            for f in fct:
                                if d_alt is None:
                                    final_model = "{}".format(mod_id_alt)
                                else:
                                    final_model = "{}-{}-{}".format(
                                        mod_id_alt, d_alt, e_alt
                                    )

                                # save forecast option set in model field for this model and type
                                model_forecasts.setdefault(
                                    final_model, {"interpolated": set(), "gridded": set()}
                                )[model_types[mod_ii] or "interpolated"].add(mod_fct)

                                # re-attach the interpolation mode tag taken off above
                                if model_types[mod_ii]:
                                    final_model = "{}::{}".format(
                                        final_model, model_types[mod_ii]
                                    )

                                # append domain, ensemble, and forecast to arrays if not None, and not already set
                                if (d_alt is not None) & (d_alt not in domains):
                                    domains.append(d_alt)
                                if (e_alt is not None) & (e_alt not in ensembles):
                                    ensembles.append(e_alt)
                                if (f is not None) & (f not in forecasts):
                                    forecasts.append(f)

                                # set final model str (if not already set), as well as alias (if not None)
                                if final_model not in models:
                                    models.append(final_model)
                                    if alias is not None:
                                        aliases.append(alias)

        # throw error if a gridded model does not have the same forecast option as its
        # interpolated versions, as gridded models loaded interpolated are read for their
        # forecast days (a gridded model loaded alone has its own forecast option)
        for model, model_forecast in model_forecasts.items():
            if (not model_forecast["gridded"]) or (not model_forecast["interpolated"]):
                continue
            all_forecasts = model_forecast["gridded"] | model_forecast["interpolated"]
            if len(all_forecasts) > 1:
                options = ", ".join(sorted(fct if fct else "none" for fct in all_forecasts))
                error = f"Error: Model {model} is loaded gridded with different forecast options ({options}). "
                error += "Its gridded and interpolated versions must have the same forecast option, or none."
                self.read_instance.logger.error(error)
                sys.exit(1)

        # save forecast options set in the model field per model (of its interpolated versions,
        # or of its gridded version when it is loaded alone), to check when reading that models
        # with forecast data do not have different ones, as they are applied to all models
        # (it is only known when reading which models have forecast data)
        self.read_instance.forecast_per_model = {
            model: model_forecast["interpolated"] or model_forecast["gridded"]
            for model, model_forecast in model_forecasts.items()
        }

        # set models dictionary mapping models to aliases
        # it is mandatory to have the same number of models and alises, otherwise alises are dropped
        if (len(models) == len(aliases)) & (len(models) > 0):
            self.read_instance.alias_flag = True

            # the gridded and non-gridded versions of an experiment are the same model, so
            # they cannot be given different names, get the first alias given for each of them
            alias_per_base_model = {}
            model_inds_per_base_model = {}
            overwritten_aliases = []
            for mod_ii, (mod, alias) in enumerate(zip(models, aliases)):
                base_model = mod.replace("::gridded", "").replace("::interpolated", "")
                model_inds_per_base_model.setdefault(base_model, []).append(mod_ii)
                if base_model not in alias_per_base_model:
                    alias_per_base_model[base_model] = alias
                elif alias != alias_per_base_model[base_model]:
                    overwritten_aliases.append(
                        "{} ({} --> {})".format(
                            mod, alias, alias_per_base_model[base_model]
                        )
                    )

            # set the shared alias for the models loaded in both interpolation modes, marking
            # the gridded version, as the data labels have to stay unique to index the data
            for base_model, mod_inds in model_inds_per_base_model.items():
                if len(mod_inds) == 1:
                    continue
                for mod_ii in mod_inds:
                    alias = alias_per_base_model[base_model]
                    if models[mod_ii].endswith("::gridded"):
                        alias = "{} (gridded)".format(alias)
                    aliases[mod_ii] = alias

            # inform that some of the aliases given have been overwritten
            if overwritten_aliases:
                msg = (
                    "The gridded and non-gridded versions of a model cannot be given "
                    "different aliases, keeping the first one given: {}.".format(
                        ", ".join(overwritten_aliases)
                    )
                )
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

            models = {mod: alias for mod, alias in zip(models, aliases)}
        else:
            self.read_instance.alias_flag = False
            models = {
                mod: (
                    "{} (gridded)".format(mod.rpartition("::")[0])
                    if mod.endswith("::gridded")
                    else (mod.rpartition("::")[0] or mod)
                )
                for mod in models
            }

        # show warning if alias not possible to be set
        if (not self.read_instance.alias_flag) & (len(aliases) > 0):
            msg = "Model aliases could not be set."
            show_message(
                self.read_instance,
                msg,
                from_conf=self.read_instance.from_conf,
                deactivate=deactivate_warning,
            )

        # if models were passed but there is no valid model, show warning or exit in interpolation case
        if (self.read_instance.experiments != []) and (models == {}):
            msg = "No model data available."
            if self.read_instance.mode == "interpolation":
                error = "Error: " + msg
                self.read_instance.logger.error(error)
                sys.exit(1)
            elif self.read_instance.mode != "library":
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

        # if there is no domain set in configuration file, set it with values derived from model field and defaults (if not empty list)
        if not config_domain:
            if len(domains) > 0:
                self.read_instance.domain = domains

        # if there is no ensemble set in configuration file, set it with values derived from model field and defaults (if not empty list)
        if not config_ensemble:
            if len(ensembles) > 0:
                self.read_instance.ensemble = ensembles

        # if there is no forecast set in configuration file, set it with values derived from model field (if not empty list)
        if not config_forecast:
            if len(forecasts) > 0:
                self.read_instance.forecast = forecasts

        # check if forecast field is set correctly, otherwise throw error

        # do not allow combined, daily or day to be selected together
        if len(self.read_instance.forecast) > 1:
            combined_flag = False
            daily_flag = False
            day_flag = False
            for fct in self.read_instance.forecast:
                if "combined" in fct:
                    combined_flag = True
                if "daily" in fct:
                    daily_flag = True
                if "day" in fct:
                    day_flag = True
            if (
                (combined_flag & daily_flag)
                or (combined_flag & day_flag)
                or (daily_flag & day_flag)
            ):
                error = "Error: 'combined', 'daily' or 'day options cannot be simultaneously selected for 'forecast' variable."
                self.read_instance.logger.error(error)
                sys.exit(1)

        # set class variable models with models dictionary that have now fully set
        self.read_instance.experiments = models

    def check_model(self, model, deactivate_warning):
        """
        Check if a model-domain-ensemble combination exists in the model
        root directory and return matching options.

        Parameters
        ----------
        model : str
            Model string in the format 'modelID-domain-ensemble'.
        deactivate_warning : bool
            If True, suppresses user-facing warnings.

        Returns
        -------
        list of str
            Available models matching the input specification.
        """

        # split model
        modid, domain, ensemble = model.split("-")

        # get all possible models
        mod_path = join(self.read_instance.mod_root, self.read_instance.ghost_version)
        self.possible_models = (
            [] if not os.path.exists(mod_path) else os.listdir(mod_path)
        )

        # initialise list of possible ghost versions
        available_ghost_versions = []

        # remove possible ghost versions if they are not really in the directories
        possible_ghost_versions = list(
            set(os.listdir(self.read_instance.mod_root))
            & set(self.read_instance.possible_ghost_versions)
        )

        # if ensemble is allmembers, get all the possible ensemble members
        if ensemble == "allmembers":
            mod_found = list(
                filter(
                    lambda x: x.startswith(modid + "-" + domain), self.possible_models
                )
            )

            # search for other ghost versions
            if not mod_found:
                for ghost_version in possible_ghost_versions:
                    ghost_mod_found = list(
                        filter(
                            lambda x: x.startswith(modid + "-" + domain),
                            os.listdir(
                                join(self.read_instance.mod_root, ghost_version)
                            ),
                        )
                    )
                    if ghost_mod_found:
                        available_ghost_versions.append(ghost_version)

        # if it is a concrete ensemble, then just get the model from the list
        else:
            mod_found = [model] if model in self.possible_models else []

            # search for other ghost versions
            if not mod_found:
                available_ghost_versions = list(
                    filter(
                        lambda x: model
                        in os.listdir(join(self.read_instance.mod_root, x)),
                        possible_ghost_versions,
                    )
                )

        # if not found because of the ghost version, tell the user
        if available_ghost_versions and ("/" not in self.read_instance.network[0]):
            msg = f"There is no data available for {model} model for the current"
            msg += f" GHOST version ({self.read_instance.ghost_version}). Please check one of the available versions:"
            msg += f" {', '.join(sorted(available_ghost_versions))}"
            show_message(
                self.read_instance,
                msg,
                from_conf=self.read_instance.from_conf,
                deactivate=deactivate_warning,
            )

        return mod_found

    # TODO use inheritance in the future
    def check_model_interpolation(self, model, deactivate_warning):
        """
        Verify that a model-domain-ensemble combination is valid for interpolation
        or for downloading non-interpolated models.

        Parameters
        ----------
        model : str
            Model string in the format 'modelID-domain-ensemble'.
        deactivate_warning : bool
            If True, suppresses user-facing warnings.

        Returns
        -------
        list of str
            List containing the model string if valid or empty if the model cannot be found.
        """

        # get the cams possible datasets
        model_options = yaml.safe_load(
            open(
                join(
                    PROVIDENTIA_ROOT,
                    "settings",
                    "internal",
                    "cams",
                    "cams_dataset.yaml",
                )
            )
        )

        # split model
        modid, domain, ensemble = model.split("-")

        # accept asterisk to download all models (non-interpolated)
        if modid == "*":
            return [modid]

        # search if the modid is in the interp_models file
        # initialize model search variables
        model_exists = False
        msg = ""

        # HPC machines download (copy) and HPC interpolation
        if self.read_instance.machine != "local":
            # search in interp_models
            for model_type, model_dict in interp_models.items():
                if modid in model_dict["models"]:
                    model_exists = True
                    break

            msg += f"Cannot find the model ID '{modid}' in '{join('settings', 'interp_models.yaml')}'. Please add it to the file. "

            # HPC interpolation only
            if model_exists is False and self.read_instance.mode == "interpolation":
                # search in hpc mod_to_interp_path
                mod_to_interp_path = join(self.read_instance.mod_to_interp_root, modid)
                if os.path.exists(mod_to_interp_path):
                    model_exists = True

                msg += f"Cannot find the model ID {modid} in '{os.path.dirname(mod_to_interp_path)}'."

        # local download and interpolation
        else:
            # TODO Hardcoded ERA5
            # cams model is directly valid
            if model.startswith(tuple(model_options.keys())) or model.startswith(
                "era5_tropopause") or model.startswith("icap_ensemble"
            ) or model.startswith("bdrc_"):
                return [model]

            # local interpolation
            if self.read_instance.mode == "interpolation":
                # search in local mod_to_interp_path
                mod_to_interp_path = join(self.read_instance.mod_to_interp_root, modid)
                if os.path.exists(mod_to_interp_path):
                    model_exists = True

                msg += f"Cannot find the model ID {modid} in '{os.path.dirname(mod_to_interp_path)}'."

            # local download
            else:
                # search in interp_models
                for model_type, model_dict in interp_models.items():
                    if modid in model_dict["models"]:
                        model_exists = True
                        break

                msg += f"1. Local config: '{join('settings', 'interp_models.yaml')}'\n"

                # search in hpc mod_to_interp_path
                if model_exists is False:
                    self.read_instance.connect()
                    mod_to_interp_path = join(
                        self.read_instance.mod_to_interp_remote_path, modid, domain
                    )

                    try:
                        self.read_instance.sftp.stat(mod_to_interp_path)
                        model_exists = True
                    except FileNotFoundError:
                        msg += f"2. Remote HPC path: '{mod_to_interp_path}'\n"

                msg = (
                f"Model ID '{modid}' not found. Checked in:\n{msg}"
                + "\nPlease, add the model ID to the file or ensure it exists on the HPC path.\n"
                )

        # if model does not exist, exit
        # supressed warning deactivation
        if model_exists is False:
            show_message(
                self.read_instance, msg, from_conf=self.read_instance.from_conf
            )
            return []

        return [model]

    def check_model_download(self, model, deactivate_warning):
        """
        Verify that a model-domain-ensemble combination is available for download
        from the remote machine.

        Parameters
        ----------
        model : str
            Model string in the format 'modelID-domain-ensemble'.
        deactivate_warning : bool
            If True, suppresses user-facing warnings.

        Returns
        -------
        list of str
            List of available models matching the input specification.
            May be empty if no models are found.
        """

        # split model
        modid, domain, ensemble = model.split("-")

        # accept asterisk to download all models
        if modid == "*":
            return [modid]

        # all models pass this check because the real one is in the remote machine
        mod_found = [model]

        # connect to the remote machine
        self.read_instance.connect()

        # get all possible models
        mod_path = join(
            self.read_instance.mod_remote_path, self.read_instance.ghost_version
        )
        self.possible_models = self.read_instance.sftp.listdir(mod_path)

        # TODO repeated code, put this into a method in the future?
        # if ensemble is allmembers, get all the possible ensemble
        if ensemble == "allmembers":
            mod_found = list(
                sorted(
                    filter(
                        lambda x: x.startswith(modid + "-" + domain),
                        self.possible_models,
                    )
                )
            )

            if not mod_found:
                # initialise list of possible ghost versions
                available_ghost_versions = []

                # search for other ghost versions
                for ghost_version in self.read_instance.possible_ghost_versions:
                    ghost_mod_found = list(
                        filter(
                            lambda x: x.startswith(modid + "-" + domain),
                            self.read_instance.sftp.listdir(
                                join(self.read_instance.mod_remote_path, ghost_version)
                            ),
                        )
                    )
                    if ghost_mod_found:
                        available_ghost_versions.append(ghost_version)

                msg = f"There is no model {modid}-{domain} data for the current GHOST version ({self.read_instance.ghost_version})."
                if available_ghost_versions:
                    msg += f" Please, check one of the available versions: {', '.join(sorted(available_ghost_versions))}"
                show_message(
                    self.read_instance, msg, from_conf=self.read_instance.from_conf
                )

        return mod_found

    def check_validity(self, deactivate_warning=False):
        """
        Validate all configuration variables after parsing.

        Parameters
        ----------
        deactivate_warning : bool, optional
            If True, suppresses user-facing warnings.
        """

        # remove aliases and move the value to the destination
        for destination, option_list in self.read_instance.aliases.items():
            # values given under the destination's name or any of its aliases
            defined_values = {}
            for var in [destination] + option_list:
                val = getattr(self.read_instance, var, None)
                if val:
                    defined_values[var] = val
            defined_vars = list(defined_values)

            # with more than one name, the one given on the command line (or as a library
            # keyword) replaces those of the configuration file; otherwise exit
            if len(defined_vars) > 1:
                commandline_vars = [
                    var for var in defined_vars if var in self.commandline_fields
                ]
                if len(commandline_vars) != 1:
                    error = (
                        f"Error: You cannot define {', '.join(defined_vars)} "
                        f"at the same time. Choose one."
                    )
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                setattr(self.read_instance, destination, defined_values[commandline_vars[0]])
            elif defined_vars:
                setattr(self.read_instance, destination, defined_values[defined_vars[0]])

            # warn of names that will be deprecated
            for defined_var in defined_vars:
                if defined_var in self.read_instance.deprecated_aliases:
                    msg = (
                        f"'{defined_var}' will be deprecated in the future in favour of "
                        f"'{self.read_instance.deprecated_aliases[defined_var]}'."
                    )
                    show_message(
                        self.read_instance,
                        msg,
                        from_conf=self.read_instance.from_conf,
                        deactivate=deactivate_warning,
                    )

            # clean aliases
            for option in option_list:
                setattr(self.read_instance, option, None)

        # get non-default fields on config file if launching from a config file
        if hasattr(self.read_instance, "sub_opts"):
            self.read_instance.fields_per_section = {}
            for field_name, fields in self.read_instance.sub_opts.items():
                if field_name in self.read_instance.subsection_names:
                    section_field_name = field_name.split("·")[0]
                    self.read_instance.fields_per_section[
                        field_name
                    ] = fields.keys() - set(
                        self.read_instance.fields_per_section[section_field_name]
                    )
                else:
                    self.read_instance.fields_per_section[field_name] = set(
                        fields.keys()
                    )

            # get aliases list
            aliases = []
            for alias_list in self.read_instance.aliases.values():
                aliases += alias_list

            # remove init.yaml values from invalid fields
            self.read_instance.non_default_fields_per_section = {
                field_name: fields - set(self.init) - set(aliases)
                for field_name, fields in self.read_instance.fields_per_section.items()
            }

        # assign defaults
        for field, default in self.read_instance.default_values.items():
            current_value = getattr(self.read_instance, field)

            # skip ensemble so it is done in decompose_model
            if field == "ensemble":
                pass

            # ensure that statistic aggregation matches with the statistic_mode
            elif field == "statistic_aggregation":
                if (
                    not current_value
                    or self.read_instance.statistic_mode != "Flattened"
                ):
                    setattr(
                        self.read_instance,
                        field,
                        default[self.read_instance.statistic_mode],
                    )

            # falls back to "plots", then the hardcoded default. Either way,
            # a single entry can be a report_plots.yaml preset name (a real
            # plot type wins first) - only the first 4 are kept, and if there are
            # fewer, the empty positions are filled with "None"
            elif field == "dashboard_plots":
                if current_value in [[], "", None]:
                    dashboard_plots = (
                        self.read_instance.plots
                        if self.read_instance.plots
                        else default
                    )
                else:
                    dashboard_plots = current_value

                dashboard_plots = resolve_plots_or_preset(
                    dashboard_plots, report_plots_presets, known_plot_types
                )
                if isinstance(dashboard_plots, dict):
                    dashboard_plots = list(
                        dict.fromkeys(
                            dashboard_plots.get("summary", [])
                            + dashboard_plots.get("station", [])
                        )
                    )
                # the map is always in the first position of the dashboard, so drop it
                map_plots = [plot for plot in dashboard_plots if plot.split("-")[0] == "map"]
                if map_plots:
                    msg = (
                        f"{', '.join(map_plots)} ignored in the dashboard, as the map is always "
                        "shown in its first position and its statistic is chosen in the map settings menu."
                    )
                    show_message(
                        self.read_instance,
                        msg,
                        from_conf=self.read_instance.from_conf,
                        deactivate=deactivate_warning,
                    )
                dashboard_plots = [
                    plot for plot in dashboard_plots if plot.split("-")[0] != "map"
                ][:4]
                dashboard_plots += ["None"] * (4 - len(dashboard_plots))

                # an entry can carry a "_option" and/or "-stat" suffix (e.g. "taylor_perstation",
                # "distribution-r"), split off here; the dashboard applies the "-stat" once a real
                # data read says what stats are available. A plot type can only be shown in one
                # position, so the first of any repeats is kept and the rest are left empty
                plots = []
                self.read_instance.dashboard_plots_options = {}
                self.read_instance.dashboard_plots_stats = {}
                for entry in dashboard_plots:
                    if entry == "None":
                        plots.append(entry)
                        continue
                    plot_options = entry.split("_")[1:]
                    zstat, base_zstat, _, _, _ = get_z_statistic_info(entry)
                    base_plot_type = entry.split("-")[0] if zstat else entry.split("_")[0]
                    if base_plot_type in plots:
                        plots.append("None")
                        continue
                    plots.append(base_plot_type)
                    if plot_options:
                        self.read_instance.dashboard_plots_options[base_plot_type] = plot_options
                    if zstat:
                        self.read_instance.dashboard_plots_stats[base_plot_type] = base_zstat
                setattr(self.read_instance, field, plots)

            # same as above, for report mode
            elif (field == "report_plots") and (current_value in [[], "", None]):
                if self.read_instance.plots:
                    setattr(self.read_instance, field, self.read_instance.plots)
                else:
                    setattr(self.read_instance, field, default)

            # set the defined defaults
            elif current_value in [[], "", None]:
                if default is not None:
                    setattr(self.read_instance, field, default)
                # a network is not mandatory: with none, only models are read
                elif field == "network":
                    self.read_instance.network = []
                else:
                    error = f"Error: '{field}' was not defined in the configuration file. It is mandatory for the '{self.read_instance.mode}' mode."
                    self.read_instance.logger.error(error)
                    sys.exit(1)

            # check downsampling and upsampling
            elif field in ["interp_model_downsampling", "interp_model_upsampling"]:
                valid_values = {"interp_model_downsampling": ["mean", "median"],
                                "interp_model_upsampling": ["fill", "gaps"]}[field]
                if current_value not in valid_values:
                    error = (f"Error: {field} '{current_value}' is not valid. "
                             f"It must be one of: {', '.join(valid_values)}.")
                    self.read_instance.logger.error(error)
                    sys.exit(1)

            # statistic each plot starts with: a basic or model bias statistic, otherwise
            # the first basic statistic, with a warning
            elif field == "dashboard_plots_default_stats":
                valid_stats = list(self.read_instance.basic_stats) + list(
                    self.read_instance.modbias_stats
                )
                first_basic_stat = list(self.read_instance.basic_stats)[0]
                default_stats = {}
                for plot_type, stat in default.items():
                    if stat in valid_stats:
                        default_stats[plot_type] = stat
                    else:
                        msg = (
                            f"'{stat}' is not a basic or model bias statistic, so '{plot_type}' "
                            f"starts on '{first_basic_stat}' (dashboard_plots_default_stats)."
                        )
                        show_message(
                            self.read_instance,
                            msg,
                            from_conf=self.read_instance.from_conf,
                            deactivate=deactivate_warning,
                        )
                        default_stats[plot_type] = first_basic_stat
                setattr(self.read_instance, field, default_stats)

        # species can be written with their GHOST keys (e.g. NO2): satellite observations keep
        # the key, which names the species in settings/satellites.yaml, and with any other
        # observations each key is turned into its species name (sconcno2)
        satellites = self.read_instance.available_observations["satellites"]
        satellite_settings = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings", "satellites.yaml"))
        )

        # in download mode, satellites can be given together with stations: they are taken out
        # here, so that the rest is checked as a download of stations, and the models are also
        # downloaded for the 3D field that is interpolated to the satellites (e.g. NO2: concno2)
        self.read_instance.model_species = []
        ignored_satellites = []
        satellite_model_species = []
        if (self.read_instance.mode == "download"
                and any(network not in satellites for network in self.read_instance.network)):
            ignored_satellites = [network for network in dict.fromkeys(self.read_instance.network)
                                  if network in satellites]
        if ignored_satellites:
            ghost_parameters = load_ghost_modules("parameters", ghost_version="2.0")
            satellite_model_species = [
                ghost_parameters.output_name(speci, "profile")
                for speci in dict.fromkeys(self.read_instance.species)
                if any(speci in satellite_settings[satellite]["mapping"]
                       for satellite in ignored_satellites)
            ]
            self.read_instance.network = [network for network in self.read_instance.network
                                          if network not in satellites]
            self.read_instance.filter_species = {
                networkspeci: limits
                for networkspeci, limits in self.read_instance.filter_species.items()
                if networkspeci.split("|")[0] not in satellites
            }
            # only used with satellites
            self.read_instance.processing_level = None
            self.read_instance.processing_type = None

        satellite_observations = bool(self.read_instance.network) and all(
            network in satellites for network in self.read_instance.network
        )
        if not satellite_observations:
            self.read_instance.species = [
                self.species_from_keys(speci) for speci in self.read_instance.species
            ]

        # the same for the species of filter_species (e.g. EBAS|NO2 or NO2): kept for a
        # satellite network, or with no network when the observations are satellites, and
        # turned into species names otherwise, merging the limits of entries that end up equal
        filter_species = {}
        for networkspeci, limits in self.read_instance.filter_species.items():
            networkspeci_parts = networkspeci.split("|")
            if len(networkspeci_parts) > 1:
                keep_key = networkspeci_parts[0] in satellites
            else:
                keep_key = satellite_observations
            if not keep_key:
                networkspeci_parts[-1] = self.species_from_keys(networkspeci_parts[-1])
            filter_species.setdefault("|".join(networkspeci_parts), []).extend(limits)
        self.read_instance.filter_species = filter_species

        # map to multiple species if have * wildcard
        # also duplicate out associated network
        # remove any species for which there exists no data
        new_species = copy.deepcopy(self.read_instance.species)
        for speci_ii, speci in enumerate(self.read_instance.species):
            if speci != "*" and "*" in speci:
                # throw mapping error if species not able to be mapped
                if speci not in multispecies_map:
                    error = f'Error: not able to map species "{speci}".'
                    self.read_instance.logger.error(error)
                    sys.exit(1)

                mapped_species = multispecies_map[speci]
                del new_species[speci_ii]
                new_species[speci_ii:speci_ii] = mapped_species
                # in download mode it is not necessary to duplicate the networks
                if (self.read_instance.mode != "download") and self.read_instance.network:
                    network_to_duplicate = self.read_instance.network[speci_ii]
                    del self.read_instance.network[speci_ii]
                    self.read_instance.network[speci_ii:speci_ii] = [
                        network_to_duplicate
                    ] * len(mapped_species)
        self.read_instance.species = copy.deepcopy(new_species)

        # check if species is valid
        if self.read_instance.species:
            species = copy.deepcopy(self.read_instance.species)
            for speci in species:
                # If ACTRIS in network or framework, map speci name to BSC convention
                if "actris/actris" in self.read_instance.network:
                    # load ACTRIS mapping files
                    ghost_actris_variables = yaml.safe_load(
                        open(
                            join(
                                PROVIDENTIA_ROOT,
                                "settings",
                                "internal",
                                "actris",
                                "ghost_actris_variables.yaml",
                            )
                        )
                    )
                    if speci in ghost_actris_variables.values():
                        result = [
                            speci_bsc
                            for speci_bsc, speci_actris in ghost_actris_variables.items()
                            if speci_actris == speci
                        ]
                        if len(result) == 1:
                            idx = self.read_instance.species.index(speci)
                            self.read_instance.species[idx] = result[0]
                            speci = result[0]
                        else:
                            error = f'Error: ACTRIS species "{speci}" cannot be mapped. Replace {speci} by one of {result}.'
                            self.read_instance.logger.error(error)
                            sys.exit(1)

        # remove species that are not in the current ghost version, or, for the GHOST keys of
        # satellite observations, not parameters of GHOST 2.0
        if satellite_observations:
            valid_species = load_ghost_modules("parameters", ghost_version="2.0").standard_parameters
            species_source = "GHOST 2.0"
        else:
            valid_species = self.read_instance.available_species
            species_source = "Providentia's species reference"
        # if have species to interpolate between then check have 2 species and that both are valid
        species_to_check = [part for speci in self.read_instance.species for part in (speci.split('@') if '@' in speci and len(speci.split('@')) == 2 and all(speci.split('@')) else ([speci] if '@' not in speci else []))]
        invalid_species = list(
            set(species_to_check)
            - set(valid_species)
            - {"*"}
        )

        # if invalid species is in an interpolation pair, remove the whole pair
        for inv_speci_ii, inv_speci in enumerate(copy.deepcopy(invalid_species)):
            for speci_ii, speci in enumerate(self.read_instance.species):
                if '@' in speci:
                    split_speci = speci.split('@')
                    if (inv_speci in split_speci) & (speci not in invalid_species):
                        invalid_species.append(speci)
                        if (inv_speci not in self.read_instance.species) & (inv_speci in invalid_species):
                            invalid_species.remove(inv_speci)

        if invalid_species:
            msg = f'Removing invalid species {", ".join(invalid_species)}, not in {species_source}'
            show_message(
                self.read_instance,
                msg,
                from_conf=self.read_instance.from_conf,
                deactivate=deactivate_warning,
            )
            for inv_speci in invalid_species:
                self.read_instance.species.remove(inv_speci) 

            # exit if there are no valid species left
            if not self.read_instance.species:
                error = f"Error: No valid species in {species_source}"
                self.read_instance.logger.error(error)
                sys.exit(1)

        # satellite observations only take the GHOST keys their settings list
        # (settings/satellites.yaml), so wildcards and species pairs cannot be used either
        if satellite_observations:
            for satellite in dict.fromkeys(self.read_instance.network):
                satellite_keys = satellite_settings[satellite]["mapping"]
                not_keys = [speci for speci in self.read_instance.species
                            if speci not in satellite_keys]
                if not_keys:
                    error = (f"Error: {satellite} takes the GHOST keys of settings/satellites.yaml "
                             f"({', '.join(satellite_keys)}), so {', '.join(not_keys)} cannot be used.")
                    self.read_instance.logger.error(error)
                    sys.exit(1)

        # check if network is valid for non-dashboard modes (only works for GHOST networks)
        if self.read_instance.mode != "dashboard":
            invalid_networks = [
                network
                for network in self.read_instance.network
                if "/" not in network
                and network != "*"
                and network not in self.read_instance.ghost_available_networks
                and network not in self.read_instance.available_observations["satellites"]
            ]
            if invalid_networks:
                msg = f'Removing invalid network(s) {", ".join(invalid_networks)} for the current GHOST version ({self.read_instance.ghost_version})'
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )
                for inv_network in invalid_networks:
                    self.read_instance.network.remove(inv_network)
            # exit if there are no valid networks left (not for download as having no networks is valid)
            if self.read_instance.mode not in ["download", "library"]:
                if invalid_networks and not self.read_instance.network:
                    error = f"Error: No valid network for the current GHOST version ({self.read_instance.ghost_version})"
                    self.read_instance.logger.error(error)
                    sys.exit(1)

        # if number of networks and species is not the same,
        # and len of one of network or species == 1,
        # then duplicate respestive network/species
        # in download mode is allowed to not have a different number, so continue
        # TODO in download mode and interpolation separate this somehow.
        if self.read_instance.network and len(self.read_instance.network) != len(
            self.read_instance.species
        ) and self.read_instance.mode not in ["download", "interpolation"]:
            # 1 network?
            if len(self.read_instance.network) == 1:
                # duplicate network to match species len
                self.read_instance.network = self.read_instance.network * len(
                    self.read_instance.species
                )

            # 1 species?
            elif len(self.read_instance.species) == 1:
                # duplicate species to match network len
                self.read_instance.species = self.read_instance.species * len(
                    self.read_instance.network
                )

            # otherwise throw error
            else:
                error = 'Error: The number of "observations" and "species" fields is not the same.'
                self.read_instance.logger.error(error)
                sys.exit(1)

        # with no network there are no observations, so no GHOST or ACTRIS observations are read
        if not self.read_instance.network:
            self.read_instance.obs_active = False
            self.read_instance.reading_ghost = False
            self.read_instance.reading_actris = False
            self.read_instance.reading_satellite = False

        # throw error if one of networks are non all GHOST or non-GHOST
        # (a satellite name has no "/", so check_for_ghost alone would take it as GHOST)
        satellites = self.read_instance.available_observations["satellites"]
        for network_ii, network in enumerate(self.read_instance.network):
            is_satellite = network in satellites
            if network_ii == 0:
                self.read_instance.reading_satellite = is_satellite
                self.read_instance.reading_ghost = check_for_ghost(network) and not is_satellite
                self.read_instance.reading_actris = network == "actris/actris"
            else:
                is_ghost = check_for_ghost(network) and not is_satellite
                is_actris = network == "actris/actris"
                if is_satellite != self.read_instance.reading_satellite:
                    error = 'Error: Satellite observations cannot be mixed with station observations in "observations".'
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                if is_ghost != self.read_instance.reading_ghost:
                    error = 'Error: "observations" must be all GHOST or non-GHOST.'
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                if is_actris != self.read_instance.reading_actris:
                    error = 'Error: If actris/actris in "observations", all must be ACTRIS.'
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                self.read_instance.reading_ghost = is_ghost

        # method to compare the models with satellite observations: only one of the methods each
        # satellite lists in settings/satellites.yaml. The default is set here and not in
        # defaults.yaml, so that with station observations only a value set by the user is
        # ignored with a warning
        interp_method = self.read_instance.interp_method
        method_satellites = ignored_satellites
        if self.read_instance.reading_satellite:
            method_satellites = list(dict.fromkeys(self.read_instance.network))
        if method_satellites:
            if interp_method in [None, ""]:
                interp_method = "precise"
                self.read_instance.interp_method = interp_method
            for satellite in method_satellites:
                satellite_methods = satellite_settings[satellite]["interp_methods"]
                if interp_method not in satellite_methods:
                    error = (f"Error: interp_method '{interp_method}' is not valid for "
                             f"{satellite}. It must be one of: {', '.join(satellite_methods)}.")
                    self.read_instance.logger.error(error)
                    sys.exit(1)
        elif self.read_instance.network and interp_method not in [None, ""]:
            msg = "interp_method is only used with satellite observations, so it is ignored."
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)

        # satellite observations cannot be downloaded yet, but the models of the conf can: the
        # satellite is ignored and its species become those of the 3D model field interpolated
        # to it, which has the name GHOST 2.0 gives to data with a height (e.g. NO2: concno2)
        if (self.read_instance.mode == "download" and self.read_instance.reading_satellite
                and self.read_instance.experiments
                and str(self.read_instance.dl_mode).lower() != "obs"):
            ghost_parameters = load_ghost_modules("parameters", ghost_version="2.0")
            satellite_names = ", ".join(dict.fromkeys(self.read_instance.network))
            self.read_instance.species = [
                ghost_parameters.output_name(speci, "profile")
                for speci in dict.fromkeys(self.read_instance.species)
            ]
            # the precise method also needs the pressure of the model levels (with no species,
            # all of them are downloaded, so nothing is added)
            if interp_method == "precise" and self.read_instance.species:
                self.read_instance.species.append("p")
            msg = (f"Satellite observations ({satellite_names}) cannot be downloaded yet, only "
                   f"the models will be, for {', '.join(self.read_instance.species)}.")
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)
            self.read_instance.network = []
            self.read_instance.obs_active = False
            self.read_instance.reading_satellite = False

        # satellites given together with stations: only the models have the species of both
        if ignored_satellites:
            msg = f"Satellite observations ({', '.join(ignored_satellites)}) cannot be downloaded yet"
            if self.read_instance.experiments and str(self.read_instance.dl_mode).lower() != "obs":
                # the precise method also needs the pressure of the model levels
                if interp_method == "precise" and satellite_model_species:
                    satellite_model_species.append("p")
                self.read_instance.model_species = list(dict.fromkeys(
                    self.read_instance.species + satellite_model_species
                ))
                msg += (", the models will be downloaded for "
                        f"{', '.join(self.read_instance.model_species)}.")
            else:
                msg += ", so they are ignored."
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)

        # processing level of satellite observations: optional, but only one of the levels
        # each satellite lists in settings/satellites.yaml
        processing_level = self.read_instance.processing_level
        if self.read_instance.reading_satellite and processing_level not in [None, ""]:
            for satellite in dict.fromkeys(self.read_instance.network):
                satellite_info = satellite_settings[satellite]
                if processing_level not in satellite_info["processing_levels"]:
                    error = (f"Error: processing_level '{processing_level}' is not valid for "
                             f"{satellite}. It must be one of: "
                             f"{', '.join(satellite_info['processing_levels'])}.")
                    self.read_instance.logger.error(error)
                    sys.exit(1)

        # satellite observations without a processing level are ignored, and a processing level
        # with station observations is ignored
        if self.read_instance.network and self.read_instance.reading_satellite and processing_level in [None, ""]:
            msg = (f"{', '.join(dict.fromkeys(self.read_instance.network))} ignored: "
                   "set processing_level to use satellite observations.")
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)
            self.read_instance.network = []
            self.read_instance.obs_active = False
            self.read_instance.reading_satellite = False
        elif self.read_instance.network and not self.read_instance.reading_satellite and processing_level not in [None, ""]:
            msg = "processing_level is only used with satellite observations, so it is ignored."
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)

        # processing type of satellite observations (e.g. OFFL): only one of the types
        # each satellite lists in settings/satellites.yaml
        processing_type = self.read_instance.processing_type
        if self.read_instance.reading_satellite and processing_type not in [None, ""]:
            for satellite in dict.fromkeys(self.read_instance.network):
                satellite_info = satellite_settings[satellite]
                if processing_type not in satellite_info["processing_types"]:
                    error = (f"Error: processing_type '{processing_type}' is not valid for "
                             f"{satellite}. It must be one of: "
                             f"{', '.join(satellite_info['processing_types'])}.")
                    self.read_instance.logger.error(error)
                    sys.exit(1)

        # satellite observations without a processing type are ignored, and a processing type
        # with station observations is ignored
        if self.read_instance.network and self.read_instance.reading_satellite and processing_type in [None, ""]:
            msg = (f"{', '.join(dict.fromkeys(self.read_instance.network))} ignored: "
                   "set processing_type to use satellite observations.")
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)
            self.read_instance.network = []
            self.read_instance.obs_active = False
            self.read_instance.reading_satellite = False
        elif self.read_instance.network and not self.read_instance.reading_satellite and processing_type not in [None, ""]:
            msg = "processing_type is only used with satellite observations, so it is ignored."
            show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                         deactivate=deactivate_warning)

        # satellite observations are accepted, but only interpolation goes on with them for now
        if self.read_instance.network and self.read_instance.reading_satellite and self.read_instance.mode != "interpolation":
            action = "downloaded" if self.read_instance.mode == "download" else "read"
            error = f"Error: Satellite observations ({', '.join(self.read_instance.network)}) cannot be {action} yet."
            self.read_instance.logger.error(error)
            sys.exit(1)

        # GHOST observations can only be read for the species of the GHOST version, so in library
        # and report modes the others are removed with their network (the dashboard checks on READ)
        if (self.read_instance.network and self.read_instance.reading_ghost
                and self.read_instance.mode in ["library", "report"]):
            missing_species = list(dict.fromkeys(
                speci for speci in self.read_instance.species
                if any(part not in self.read_instance.ghost_parameter_dictionary
                       for part in speci.split("@"))
            ))
            if missing_species:
                is_are = "is" if len(missing_species) == 1 else "are"
                msg = (f"Species {', '.join(missing_species)} {is_are} not in GHOST version "
                       f"{self.read_instance.ghost_version}, it will not be read.")
                show_message(self.read_instance, msg, from_conf=self.read_instance.from_conf,
                             deactivate=deactivate_warning)
                kept = [(network, speci) for network, speci
                        in zip(self.read_instance.network, self.read_instance.species)
                        if speci not in missing_species]
                if not kept:
                    error = f"Error: No valid species for the current GHOST version ({self.read_instance.ghost_version})"
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                self.read_instance.network = [network for network, _ in kept]
                self.read_instance.species = [speci for _, speci in kept]

        # fields of the GHOST version for GHOST observations, of the species reference otherwise
        if self.read_instance.network:
            apply_ghost_version_fields(self.read_instance)

        # if only one network or species, save in list
        if len(self.read_instance.network) == 1:
            self.read_instance.network = [self.read_instance.network[0]]
        if len(self.read_instance.species) == 1:
            self.read_instance.species = [self.read_instance.species[0]]

        # initialise networkspeci as first network and species pair
        if self.read_instance.network and self.read_instance.species:
            self.read_instance.networkspeci = "{}|{}".format(
                self.read_instance.network[0], self.read_instance.species[0]
            )

        # check resolution
        # if not interpolation or download, get first resolution in list
        if ("," in self.read_instance.resolution) and (
            self.read_instance.mode not in ["interpolation", "download"]
        ):
            default = self.read_instance.resolution.split(",")[0]
            msg = "Resolution (resolution) contains multiple values. Using '{}' as default.".format(
                default
            )
            show_message(
                self.read_instance,
                msg,
                from_conf=self.read_instance.from_conf,
                deactivate=deactivate_warning,
            )
            self.read_instance.resolution = default

        # copy value of resolution into model_resolution
        if (
            self.read_instance.mode == "download"
            and not self.read_instance.model_resolution
        ):
            self.read_instance.model_resolution = self.read_instance.resolution

        # set active resolution, resampling_resolution when set, otherwise resolution
        if self.read_instance.resampling_resolution != "None":
            self.read_instance.active_resolution = (
                self.read_instance.resampling_resolution
            )
        else:
            self.read_instance.active_resolution = self.read_instance.resolution

        # check and format start_date and end_date
        dates = ["start_date", "end_date"]
        for date_var_name in dates:
            date = getattr(self.read_instance, date_var_name)

            # minimum/maximum dates
            if date == "*":
                pass
            # YYYYMMDD
            elif len(date) == 8:
                if self.read_instance.mode == "interpolation":
                    # interpolation works per month, so round end date up to the next month
                    # when it is not the first day (end date is exclusive)
                    if date_var_name == "end_date" and date[6:8] != "01":
                        date = (
                            datetime.strptime(date[:6], "%Y%m") + relativedelta(months=1)
                        ).strftime("%Y%m%d")
                    setattr(self.read_instance, date_var_name, date[:-2])
            # YYYYMM
            elif len(date) == 6:
                if self.read_instance.mode != "interpolation":
                    setattr(self.read_instance, date_var_name, date + "01")
            # throw error if format is not valid
            else:
                error = (
                    f"Error: Invalid value or format for '{date_var_name}': '{date}'."
                )
                self.read_instance.logger.error(error)
                sys.exit(1)

        # check end date is bigger than start date
        if self.read_instance.start_date != "*" and self.read_instance.end_date != "*":
            if self.read_instance.start_date > self.read_instance.end_date:
                error = f"Error: Start date ({self.read_instance.start_date}) exceeds end date ({self.read_instance.end_date})."
                self.read_instance.logger.error(error)
                sys.exit(1)
            # in interpolation, if months are the same add a month to end date
            elif (
                self.read_instance.start_date == self.read_instance.end_date
                and self.read_instance.mode == "interpolation"
            ):
                self.read_instance.end_date = (
                    datetime.strptime(self.read_instance.start_date, "%Y%m")
                    + relativedelta(months=1)
                ).strftime("%Y%m")
                msg = f"Setting end date to be {self.read_instance.end_date} for interpolation."
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

        # create empty directories for the observations and models
        if MACHINE == "local":
            for path in [
                self.read_instance.nonghost_root,
                self.read_instance.ghost_root,
                self.read_instance.mod_root,
                self.read_instance.mod_to_interp_root,
            ]:
                if not os.path.exists(path):
                    os.makedirs(path)

        # check for what to download if there's both networks and model output
        if (
            self.read_instance.network
            and self.read_instance.experiments
            and self.read_instance.mode == "download"
        ):
            valid_modes = ["both", "obs", "mod"]

            # validate and format correctly dl_mode
            if self.read_instance.dl_mode:
                mode = str(self.read_instance.dl_mode).lower()
                if mode not in valid_modes:
                    error = f"Error: Invalid 'dl_mode': '{self.read_instance.dl_mode}'. Expected 'both', 'obs' or 'mod'."
                    self.read_instance.logger.error(error)
                    sys.exit(1)
                self.read_instance.dl_mode = mode

            # select models in case it is a storage5 transfer
            elif self.read_instance.machine == "storage5":
                self.read_instance.dl_mode = "mod"

            # if not provided, ask user interactively
            else:
                while True:
                    user_input = input(
                        "\nWhich type of data do you want to download? Observational, modelled or both? ([both]/obs/mod): "
                    ).lower()

                    self.read_instance.dl_mode = user_input or "both"
                    if self.read_instance.dl_mode in valid_modes:
                        break

        # set modID, domain, ensemble, forecast from model name
        self.decompose_models(deactivate_warning)

        # before checking the model check that the remote download has the interpolated tag as False, if not exit
        if (
            self.read_instance.mode == "download"
            and MACHINE in ["storage5", "nord4"]
            and self.read_instance.dl_interpolated is True
        ):
            error = f"Error: Nothing from the {self.read_instance.section} section was copied to gpfs, change the interpolated field to 'False'."
            self.read_instance.logger.error(error)
            sys.exit(1)

        # check multiprocessing for interpolation in local runs, and activate if not on
        if (
            (MACHINE == "local")
            and (not self.read_instance.interp_multiprocessing)
            and (self.read_instance.mode == "interpolation")
        ):
            msg = "During interpolation, multiprocessing must be turned on for local runs, activating..."
            show_message(
                self.read_instance,
                msg,
                from_conf=self.read_instance.from_conf,
                deactivate=deactivate_warning,
            )
            self.read_instance.interp_multiprocessing = True
            if 1 <= self.read_instance.n_cpus <= self.read_instance.available_cpus:
                default = self.read_instance.n_cpus
            else:
                default = self.read_instance.available_cpus
                msg = "Number of CPUs ('{}') cannot be superior than number of available CPUs ('{}') ".format(
                    self.read_instance.n_cpus, default
                )
                msg += "or less than 1. Using '{}' as default.".format(default)
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )
            self.read_instance.n_cpus = default

        # visualisation only validity checks
        if self.read_instance.mode not in ["download", "interpolation"]:
            # do checks on filter_species
            filter_species_copy = copy.deepcopy(self.read_instance.filter_species)
            invalid_filter_species = []
            for networkspeci, filter_species in filter_species_copy.items():
                # if have a separator then perform some checks
                if "|" in networkspeci:
                    networkspeci_split = networkspeci.split("|")
                    network = networkspeci_split[0]
                    speci = networkspeci_split[1]
                    # check if species is valid
                    if speci not in self.read_instance.parameter_dictionary:
                        invalid_filter_species.append(networkspeci)
                    # check if network is valid (only works for GHOST networks)
                    elif ("/" not in network) and (
                        network not in self.read_instance.ghost_available_networks
                    ):
                        invalid_filter_species.append(networkspeci)
                # if do not have a separator then perform some checks
                else:
                    # if have just defined a network, then throw error as cannot assume species to filter by
                    if networkspeci in self.read_instance.ghost_available_networks:
                        invalid_filter_species.append(networkspeci)
                    # if have more than 1 network, then throw error as cannot assume network to filter by
                    elif len(self.read_instance.network) > 1:
                        invalid_filter_species.append(networkspeci)
                    # elif have just 1 network, then try to see if can assume network to filter by, and if not throw error
                    elif len(self.read_instance.network) == 1:
                        # check if species is valid
                        if networkspeci not in self.read_instance.parameter_dictionary:
                            invalid_filter_species.append(networkspeci)
                        # if valid, then define new networkspeci and assign it, deleting the previous entry
                        else:
                            new_networkspeci = "{}|{}".format(
                                self.read_instance.network[0], networkspeci
                            )
                            if (
                                new_networkspeci
                                in self.read_instance.filter_species.keys()
                            ):
                                for filter_speci in filter_species:
                                    self.read_instance.filter_species[
                                        new_networkspeci
                                    ].append(filter_speci)
                            else:
                                self.read_instance.filter_species[
                                    new_networkspeci
                                ] = filter_species
                            del self.read_instance.filter_species[networkspeci]

            # give error if have invalid filter species, and remove them from filter_species
            if invalid_filter_species:
                msg = f'Removing invalid filter species {", ".join(invalid_filter_species)} for the current GHOST version ({self.read_instance.ghost_version})'
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )
                for invalid_filter_speci in invalid_filter_species:
                    del self.read_instance.filter_species[invalid_filter_speci]

            # the dashboard always colocates spatially, as its station selection and plots take
            # the same stations in every network and species
            if (self.read_instance.mode == "dashboard") and (
                not self.read_instance.spatial_colocation
            ):
                self.read_instance.spatial_colocation = True
                msg = "Spatial colocation (spatial_colocation) is always active in the dashboard."
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

            # if filter_species is active, and spatial_colocation is not active, then cannot filter by species
            # set filter_species to empty dict and advise user of this
            if (self.read_instance.filter_species) and (
                not self.read_instance.spatial_colocation
            ):
                self.read_instance.filter_species = {}
                msg = "Spatial colocation (spatial_colocation) must be set to True if wanting to filter by species."
                show_message(
                    self.read_instance,
                    msg,
                    from_conf=self.read_instance.from_conf,
                    deactivate=deactivate_warning,
                )

            # create variable for all unique species (plus filter species)
            # if are interpolating between species keep only observational species 
            species_plus_filter_species = [speci.split('@')[1] if '@' in speci else speci for speci in self.read_instance.species]
            if self.read_instance.filter_species:
                for networkspeci in self.read_instance.filter_species:
                    speci = networkspeci.split("|")[1]
                    if speci not in self.read_instance.species:
                        species_plus_filter_species.append(speci)

            # set lower_bound and upper_bound as dicts with the limits given per network and species
            # (including filter networks and species), in the units of the data, so that a species
            # read from several networks has a limit per network; those with no limit given are
            # left out, and get the species reference limits, converted to the units of the data,
            # when the data are filtered (get_default_bounds), as only then are those units known
            # (one limit per "observations" / "species" pair, keyed as networkspecies)
            bound_networkspecies = [
                "{}|{}".format(network, speci)
                for network, speci in zip(self.read_instance.network, self.read_instance.species)
            ]
            bound_networkspecies_plus_filter = bound_networkspecies + [
                networkspeci
                for networkspeci in (self.read_instance.filter_species or {})
                if networkspeci not in bound_networkspecies
            ]

            # lower_bound
            # type is dict, then every network and species takes the default limit
            if isinstance(self.read_instance.lower_bound, dict):
                self.read_instance.lower_bound = {}
            # otherwise set list values to dict, saving limits per network and species
            # if have just 1 limit apply for all read networks and species, but if have multiple,
            # set limits per network and species
            # throw error if have multiple lower bounds, but not equal to number of species to read
            else:
                lower_bound_dict = {}
                if len(self.read_instance.lower_bound) == 1:
                    for networkspeci in bound_networkspecies_plus_filter:
                        lower_bound_dict[networkspeci] = self.read_instance.lower_bound[0]
                elif len(self.read_instance.lower_bound) > 1:
                    if len(self.read_instance.species) != len(
                        self.read_instance.lower_bound
                    ):
                        error = 'Error: "lower_bound" variable must be same length as number of network and species pairs read.'
                        self.read_instance.logger.error(error)
                        sys.exit(1)
                    else:
                        for networkspeci_ii, networkspeci in enumerate(bound_networkspecies):
                            lower_bound_dict[networkspeci] = self.read_instance.lower_bound[
                                networkspeci_ii
                            ]
                self.read_instance.lower_bound = lower_bound_dict

            # upper_bound
            # type is dict, then every network and species takes the default limit
            if isinstance(self.read_instance.upper_bound, dict):
                self.read_instance.upper_bound = {}
            # otherwise set list values to dict, saving limits per network and species
            # if have just 1 limit apply for all read networks and species, but if have multiple,
            # set limits per network and species
            # throw error if have multiple upper bounds, but not equal to number of species to read
            else:
                upper_bound_dict = {}
                if len(self.read_instance.upper_bound) == 1:
                    for networkspeci in bound_networkspecies_plus_filter:
                        upper_bound_dict[networkspeci] = self.read_instance.upper_bound[0]
                elif len(self.read_instance.upper_bound) > 1:
                    if len(self.read_instance.species) != len(
                        self.read_instance.upper_bound
                    ):
                        error = 'Error: "upper_bound" variable must be same length as number of network and species pairs read.'
                        self.read_instance.logger.error(error)
                        sys.exit(1)
                    else:
                        for networkspeci_ii, networkspeci in enumerate(bound_networkspecies):
                            upper_bound_dict[networkspeci] = self.read_instance.upper_bound[
                                networkspeci_ii
                            ]
                self.read_instance.upper_bound = upper_bound_dict

            # check bounds inside filter_species
            if self.read_instance.filter_species:
                for networkspeci in self.read_instance.filter_species:
                    for networkspeci_limit_ii, networkspeci_limit in enumerate(
                        self.read_instance.filter_species[networkspeci]
                    ):
                        # get bounds
                        lower_limit = networkspeci_limit[0]
                        upper_limit = networkspeci_limit[1]
                        filter_species_fill_value = networkspeci_limit[2]

                        # modify lower bound to be :, contain > or >=
                        # if lower bound has a < symbol, change it to >, and show message
                        if "<" in lower_limit:
                            msg = "filter_species lower bound ({}) for {} cannot contain < or <=. ".format(
                                lower_limit, networkspeci
                            )
                            lower_limit = ">=" + lower_limit.replace("<", "").replace(
                                "=", ""
                            )
                            msg += "Setting it to be {}.".format(lower_limit)
                            show_message(
                                self.read_instance,
                                msg,
                                from_conf=self.read_instance.from_conf,
                                deactivate=deactivate_warning,
                            )
                        # if have no symbols then change it to be >=
                        elif (":" not in lower_limit) and (">" not in lower_limit):
                            lower_limit = ">=" + lower_limit

                        # modify upper bound to be :, contain < or <=
                        # if upper bound has a > symbol, change it to <, and show message
                        if ">" in upper_limit:
                            msg = "filter_species upper bound ({}) for {} cannot contain > or >=. ".format(
                                upper_limit, networkspeci
                            )
                            upper_limit = "<=" + upper_limit.replace(">", "").replace(
                                "=", ""
                            )
                            msg += "Setting it to be {}.".format(upper_limit)
                            show_message(
                                self.read_instance,
                                msg,
                                from_conf=self.read_instance.from_conf,
                                deactivate=deactivate_warning,
                            )
                        # if have no symbols then change it to be <=
                        elif (":" not in upper_limit) and ("<" not in upper_limit):
                            upper_limit = "<=" + upper_limit

                        # update symbols next to values
                        self.read_instance.filter_species[networkspeci][
                            networkspeci_limit_ii
                        ] = [lower_limit, upper_limit, filter_species_fill_value]

            # create a variable to set qa per species (including filter species), setting defaults in the process
            if isinstance(self.read_instance.qa, dict):
                # default qa for the final network (qa is parsed before the network of the
                # configuration file, so its default would not be the one of ACTRIS)
                self.parse_parameter("qa", None)
                self.read_instance.qa_per_species = {
                    speci: get_default_qa(self.read_instance, speci)
                    for speci in species_plus_filter_species
                }
                # set qa to be first of qa per species pairs
                if len(self.read_instance.qa_per_species) > 0:
                    self.read_instance.qa = self.read_instance.qa_per_species[
                        list(self.read_instance.qa_per_species.keys())[0]
                    ]
            else:
                self.read_instance.qa_per_species = {
                    speci: self.read_instance.qa
                    for speci in species_plus_filter_species
                }

            # check calibration factor
            if self.read_instance.calibration_factor:
                # detect if calibration factor is passed by model
                calibration_by_model = self.read_instance.calibration_factor[0][
                    0
                ] not in ["+", "-", "*", "/"]

                # control that calibration factor not by model can only be one element
                if (
                    not calibration_by_model
                    and len(self.read_instance.calibration_factor) > 1
                ):
                    error = "Error: When calibration factor is not provided by the model, only one value can be passed."
                    self.read_instance.logger.error(error)
                    sys.exit(1)

                # create dictionary per model
                calibration_factor_dict = {}

                # if calibration is by model
                if calibration_by_model:
                    for i, model in enumerate(self.read_instance.experiments):
                        for calibration_factor in self.read_instance.calibration_factor:
                            if model in calibration_factor:
                                calibration_factor_mod = calibration_factor.split("(")[
                                    1
                                ][:-1]
                                calibration_factor_dict[model] = calibration_factor_mod
                # if the same calibration is applied to all models
                else:
                    calibration_factor_dict = {
                        model: self.read_instance.calibration_factor[0]
                        for model in self.read_instance.experiments
                    }

                # replace calibration factors by new dictionary
                self.read_instance.calibration_factor = calibration_factor_dict

            # add to qa
            if self.read_instance.add_qa:
                for qa_flag_to_add in self.read_instance.add_qa:
                    if qa_flag_to_add not in self.read_instance.qa:
                        self.read_instance.qa.append(qa_flag_to_add)
                    for speci in self.read_instance.qa_per_species:
                        if (
                            qa_flag_to_add
                            not in self.read_instance.qa_per_species[speci]
                        ):
                            self.read_instance.qa_per_species[speci].append(
                                qa_flag_to_add
                            )

                self.read_instance.qa = sorted(self.read_instance.qa)
                for speci in self.read_instance.qa_per_species:
                    self.read_instance.qa_per_species[speci] = sorted(
                        self.read_instance.qa_per_species[speci]
                    )

            # subtract from qa
            if self.read_instance.subtract_qa:
                for qa_flag_to_remove in self.read_instance.subtract_qa:
                    if qa_flag_to_remove in self.read_instance.qa:
                        self.read_instance.qa.remove(qa_flag_to_remove)
                    for speci in self.read_instance.qa_per_species:
                        if (
                            qa_flag_to_remove
                            in self.read_instance.qa_per_species[speci]
                        ):
                            self.read_instance.qa_per_species[speci].remove(
                                qa_flag_to_remove
                            )

                self.read_instance.qa = sorted(self.read_instance.qa)
                for speci in self.read_instance.qa_per_species:
                    self.read_instance.qa_per_species[speci] = sorted(
                        self.read_instance.qa_per_species[speci]
                    )

            # add to flags
            if self.read_instance.add_flags:
                for flag_to_add in self.read_instance.add_flags:
                    if flag_to_add not in self.read_instance.flags:
                        self.read_instance.flags.append(flag_to_add)

                self.read_instance.flags = sorted(self.read_instance.flags)

            # subtract from flags
            if self.read_instance.subtract_flags:
                for flag_to_remove in self.read_instance.subtract_flags:
                    if flag_to_remove in self.read_instance.flags:
                        self.read_instance.flags.remove(flag_to_remove)

                self.read_instance.flags = sorted(self.read_instance.flags)

    def switch_logging(self):
        """Set up logging for the session, either to a file or to the terminal."""

        # create logger
        self.read_instance.logger = logging.getLogger("")
        self.read_instance.logger.setLevel(logging.INFO)

        # remove previous handlers
        while self.read_instance.logger.handlers:
            self.read_instance.logger.removeHandler(
                self.read_instance.logger.handlers[0]
            )

        # interpolation does not use this feature
        if (
            self.read_instance.logfile is not None
            and self.read_instance.mode != "interpolation"
        ):
            # default path, default name
            if self.read_instance.logfile:
                # get log filename and filepath
                timestamp = datetime.now().strftime("%Y%m%d%H%M%S")
                filename = f"{timestamp}.log"
            # default path, custom name
            else:
                filename = str(self.read_instance.logfile)

            # custom path, custom name (no need of creating the file path)
            if (
                type(self.read_instance.logfile) is str
                and os.sep in self.read_instance.logfile
            ):
                file_path = self.read_instance.logfile
            # default path (the file name depends on the mode)
            else:
                # get the mode being used right now
                mode = (
                    self.read_instance.mode
                    if self.read_instance.mode != "library"
                    else "notebook"
                )
                file_path = join(PROVIDENTIA_ROOT, "logs", mode, filename)

            # redirect output to a file
            handler = logging.FileHandler(file_path)
            print(f"Output redirected to {file_path}")

        else:
            # redirect output to terminal
            handler = logging.StreamHandler(sys.stdout)

        formatter = logging.Formatter("%(message)s")
        handler.setFormatter(formatter)
        self.read_instance.logger.addHandler(handler)

        # suppress paramiko logs in download
        if self.read_instance.mode == "download":
            logging.getLogger("paramiko").setLevel(logging.WARNING)


def read_conf(self, fpath=None):
    """
    Parse a configuration file and extract sections, subsections and their attributes.

    Parameters
    ----------
    fpath : str, optional
        Path to the configuration file.

    Returns
    -------
    res : dict
        Dictionary mapping each section/subsection to its key-value attributes.
    all_sections_modified : list of str
        List of all section and subsection names after modification (e.g. SECTIONA, SECTIONA·Spain).
    parent_sections : list of str
        List of of only section names without subsections.
    subsections_modified : list of str
        List of all subsection names after modification (e.g. SECTIONA·Spain).
    filenames : list of str
        List of report filenames found in the configuration (if any).
    """

    res = {}
    config = {}
    all_sections = []
    all_sections_modified = []
    all_sections_commented = []
    repeated_subsections = []
    repeated_subsections_modified = {}
    subsections = []
    subsections_modified = []
    parent_sections = []
    filenames = []

    # get section names (e.g. [SECTIONA], [[Spain]]) and modified names (e.g. SECTIONA, SECTIONA-Spain)
    with open(fpath) as file:
        for line in file:
            if "[" in line and "]" in line and "[[" not in line and "]]" not in line:
                section = line.strip()
                # if first character is comment do not parse section
                if section[0] != "#":
                    section_modified = section.split("[")[1].split("]")[0]
                    if section_modified not in all_sections_modified:
                        parent_sections.append(section_modified)
                        all_sections_modified.append(section_modified)
                    else:
                        error = "Error: It is not possible to have two sections with the same name."
                        self.logger.error(error)
                        sys.exit(1)
            elif "[[" in line and "]]" in line:
                subsection = line.strip()
                # if first character is comment do not parse subsection
                if subsection[0] != "#":
                    subsection_modified = (
                        section_modified + "·" + line.split("[[")[1].split("]]")[0]
                    )
                    subsections.append(subsection)
                    subsections_modified.append(subsection_modified)
                    all_sections_modified.append(subsection_modified)

            if "[" in line and "]" in line:
                # if first character is comment then add section to list to avoid parsing
                if line.strip()[0] == "#":
                    all_sections_commented.append(line.strip())
                else:
                    line_strip = line.strip().split("#")[0]
                    all_sections.append(line_strip.strip())

    # get repeated elements
    repetition_counts = {
        section: subsections_modified.count(section) for section in subsections_modified
    }
    for section, counts in repetition_counts.items():
        if counts > 1:
            repeated_subsections.append(section)
            repeated_subsections_modified[section] = [
                x
                for x in all_sections_modified
                if section.split("[[")[1].split("]]")[0] in x
            ]

    # get attributes for each section and store in dict
    for (i, section), section_modified in zip(
        enumerate(all_sections), all_sections_modified
    ):
        repetition = 0
        copy = False
        config[section_modified] = {}
        with open(fpath) as file:
            for line in file:
                # allow # after first character to partially comment lines
                line_strip = line.split("#")[0].strip()

                # get current section
                if (
                    "[" in line
                    and "]" in line
                    and "[[" not in line
                    and "]]" not in line
                ):
                    current_section = line_strip.replace("[", "").replace("]", "")

                # get current subsection
                if ("[[" in line_strip) and ("]]" in line_strip):
                    current_modified_subsection = (
                        current_section
                        + "·"
                        + line_strip.replace("[[", "").replace("]]", "")
                    )

                # parsing all but last section
                if section_modified != all_sections_modified[-1]:
                    # start of relevant section
                    if line_strip == all_sections[i]:
                        # if subsection, make sure its section corresponds to current section to avoid
                        # problems with repeated subsection names (SECTIONA·SUBSECTION, SECTIONB·SUBSECTION)
                        if ("[[" in line_strip) and ("]]" in line_strip):
                            if current_modified_subsection != section_modified:
                                copy = False
                            else:
                                copy = True
                        elif line_strip in repeated_subsections:
                            position = repeated_subsections_modified[section].index(
                                section_modified
                            )
                            if position == repetition:
                                copy = True
                            else:
                                copy = False
                            repetition += 1
                        else:
                            copy = True
                        continue
                    # start of next section or commented section
                    elif (line_strip == all_sections[i + 1]) or (
                        line_strip in all_sections_commented
                    ):
                        copy = False
                        continue

                # parsing last section
                else:
                    # start of relevant section ?
                    if line_strip == all_sections[-1]:
                        # if subsection, make sure its section corresponds to current section to avoid
                        # problems with repeated subsection names (SECTIONA·SUBSECTION, SECTIONB·SUBSECTION)
                        if ("[[" in line_strip) and ("]]" in line_strip):
                            if current_modified_subsection != section_modified:
                                copy = False
                            else:
                                copy = True
                        elif line_strip in repeated_subsections:
                            position = repeated_subsections_modified[section].index(
                                section_modified
                            )
                            if position == repetition:
                                copy = True
                            else:
                                copy = False
                            repetition += 1
                        else:
                            copy = True
                        continue

                    # start of commented section
                    elif line_strip in all_sections_commented:
                        copy = False
                        continue

                # set section attributes
                if copy:
                    # if lines are not empty and not commented
                    if (line_strip != "") and ("#" not in line_strip):
                        # initial definition of parameter - value
                        if "=" in line_strip:
                            key = line_strip.split("=", 1)[0].strip()
                            value = line_strip.split("=", 1)[1].strip()
                            config[section_modified][key] = value

                        # lines after adding line breaks for long values
                        # make sure it is not a section name
                        elif ("=" not in line_strip) and (
                            line_strip not in all_sections
                        ):
                            # get last key and add current value to values from last key
                            last_key = list(config[section_modified].keys())[-1]
                            value = (
                                config[section_modified][last_key] + line_strip.strip()
                            )

                            # update values for last key in dict
                            del config[section_modified][last_key]
                            config[section_modified][last_key] = value

    # add section attributes to subsection if do not exist there (e.g. add SECTIONA values to SECTIONA-Spain)
    for section_modified in all_sections_modified:
        # reset res variable
        res_sub = {}

        # determine if subsection or not
        if "·" in section_modified:
            is_subsection = True
            par_section = section_modified.split("·")[0]
            # add attributes from parent section
            for par_k, par_val in config[par_section].items():
                # if first character of key is comment character (#), do not parse this attribute
                if par_k[0] == "#":
                    continue
                # transform str booleans, ints, floats etc. to their real type if possible
                try:
                    par_val = ast.literal_eval(par_val)
                except:
                    pass
                res_sub[par_k] = par_val
        else:
            is_subsection = False

        # add attributes from current section/subsection
        for k, val in config[section_modified].items():
            if not is_subsection:
                # store filename
                if k == "report_filename":
                    filenames.append(val)

            # if first character of key is comment character (#), do not parse this attribute
            if k[0] == "#":
                continue
            # overwrite attributes from current subsection
            # transform str booleans, ints, floats etc. to their real type if possible
            try:
                val = ast.literal_eval(val)
            except:
                pass
            res_sub[k] = val

        # store pairs into res variable
        res[section_modified] = res_sub

    return res, all_sections_modified, parent_sections, subsections_modified, filenames


def write_conf(section, subsection, fpath, opts):
    """
    Write configuration sections and subsections to a file.

    Parameters
    ----------
    section : str
        Name of the main section to write.
    subsection : str
        Name of the subsection to write.
    fpath : str
        Path to the output configuration file.
    opts : dict
        Dictionary containing options for each section and subsection.
    """

    config = configparser.RawConfigParser()

    # keep option names case-sensitive (e.g. GSFC_coastline_proximity)
    config.optionxform = str
    
    # update configuration
    for section, section_name in zip(["section", "subsection"], [section, subsection]):
        if opts[section]:
            config.add_section(section_name)
            for item in opts[section]:
                val = opts[section][item]
                config.set(section_name, item, val)

    # write configuration
    with open(fpath, "w") as configfile:
        config.write(configfile)


def load_conf(self, fpath=None):
    """
    Load an existing Providentia configuration file and set `read_instance`
    attributes using using the `read_conf` function.

    Parameters
    ----------
    fpath : str, optional
        Path to the configuration file. If invalid, the method exits with an error.
    """

    from providentia.configuration import read_conf

    if fpath is None:
        self.read_instance.logger.error("No configuration file found")
        sys.exit(1)

    # if DEFAULT is not present, then return
    if not os.path.isfile(fpath):
        self.read_instance.logger.error(f"Error {fpath}")
        return

    (
        self.sub_opts,
        self.all_sections,
        self.parent_section_names,
        self.subsection_names,
        self.filenames,
    ) = read_conf(self, fpath)


def get_subsection_opts(read_instance):
    """
    Get the options of the current subsection, with the fields fixed per section
    (`fixed_section_vars` in init.yaml) set to the section's values.

    Parameters
    ----------
    read_instance : object
        Instance of the mode (Report or Library) with the options of the configuration file.

    Returns
    -------
    dict
        The subsection's options.
    """

    subsection_opts = read_instance.sub_opts[read_instance.subsection]

    # subsections inherit the section's options, so a fixed field missing from the section was
    # set in the subsection, and there is no section value to replace it with
    for k in subsection_opts:
        if (k in read_instance.fixed_section_vars) and (k not in read_instance.section_opts):
            error = (f'Error: "{k}" is set in subsection "{read_instance.subsection}" but not in its section. '
                     f'It cannot change per subsection: set it in section "{read_instance.section}".')
            read_instance.logger.error(error)
            sys.exit(1)

    # ensure all fixed section variables defined in subsection have same value as current section variables
    return {
        k: (read_instance.section_opts[k] if k in read_instance.fixed_section_vars else val)
        for (k, val) in subsection_opts.items()
    }


def split_options(read_instance, conf_string, separator="||"):
    """
    Parse a configuration string to extract "keep" and "remove" options.

    Parameters
    ----------
    read_instance : object
        Stores the instance of the current mode being used, such as
        'dashboard', 'download', 'report' or 'interpolation'.
    conf_string : str
        A string containing the keep/remove definitions,
        e.g. "keep:option1,option2 || remove:option3,option4".
    separator : str, optional
        Separator between keep and remove sections (default is "||").
    """

    keeps, removes = [], []

    if separator not in conf_string:
        if ("keep:" in conf_string) and ("remove:" not in conf_string):
            keep_start = conf_string.find("keep:")
            keeps = conf_string[keep_start + 5 :]
            keeps = keeps.split(",")
            keeps = [k.strip() for k in keeps]
        elif ("keep:" not in conf_string) and ("remove:" in conf_string):
            remove_start = conf_string.find("remove:")
            removes = conf_string[remove_start + 7 :]
            removes = removes.split(",")
            removes = [r.strip() for r in removes]
        elif ("keep:" in conf_string) and ("remove:" in conf_string):
            msg = "In order to define both keep and remove options, they must be separated by ||."
            show_message(msg, from_conf=read_instance.from_conf)
        else:
            keeps = conf_string[:]
            keeps = keeps.split(",")
            keeps = [k.strip() for k in keeps]
    else:
        if "keep:" in conf_string:
            keep_start, keep_end = conf_string.find("keep:"), conf_string.find(
                separator
            )
            keeps = conf_string[keep_start + 5 : keep_end]
            keeps = keeps.split(",")
            keeps = [k.strip() for k in keeps]
        if "remove:" in conf_string:
            remove_start = conf_string.find("remove:")
            removes = conf_string[remove_start + 7 :]
            removes = removes.split(",")
            removes = [r.strip() for r in removes]

    return keeps, removes
