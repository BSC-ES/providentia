""" Auxiliary functions """

import datetime
import importlib.util
import os
import socket
import sys
import time

import numpy as np
import yaml

from .unit_converter import UnitConverter, get_molecular_mass

CURRENT_PATH = os.path.abspath(os.path.dirname(__file__))
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])

# timesteps per day of the model resolutions that can have forecast data, used to count
# complete forecast days in the same way when reading and when interpolating
TIMESTEPS_PER_DAY = {
    "hourly": 24,
    "hourly_instantaneous": 24,
    "3hourly": 8,
    "3hourly_instantaneous": 8,
    "6hourly": 4,
    "6hourly_instantaneous": 4,
    "daily": 1,
}

# colourmap roles a statistic can need - see settings/colourmaps.yaml
COLOURMAP_ROLES = [
    "sequential",
    "diverging",
    "sequential_low_best",
    "sequential_high_best",
]
# shown in the dashboard's preset selector once land, ocean or colourmap have
# been changed individually, so the box never names a preset that is no longer
# what is on screen
COLOUR_PRESET_CUSTOM = "Custom"
_colourmaps = None


def load_colourmaps():
    """
    Load the colourmap roles and map colour presets from
    settings/colourmaps.yaml, reading the file once and keeping it.

    Returns
    -------
    dict
        Parsed colourmaps configuration, with a "presets" key
    """

    global _colourmaps
    if _colourmaps is None:
        _colourmaps = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/colourmaps.yaml"))
        )

    return _colourmaps


def get_colour_presets():
    """
    Get the map colour presets.

    Returns
    -------
    dict
        Preset name to its land/ocean colours and colourmap per role
    """

    return load_colourmaps().get("presets", {})


def get_role_colourmap(role, preset_name=None):
    """
    Get the colourmap for a statistic role, from a preset if one is named and
    defines that role, otherwise from the first preset.

    Parameters
    ----------
    role : str
        Colourmap role, one of COLOURMAP_ROLES
    preset_name : str, optional
        Name of the active map colour preset

    Returns
    -------
    str or None
        Colourmap name, or None if the role is not defined anywhere
    """

    presets = get_colour_presets()
    preset = presets.get(preset_name or "", {})
    # as with the land and ocean colours, an unnamed (or unknown) preset still
    # has to give the colourbar something to draw with, so the first preset
    # stands in - see get_map_colours()
    fallback = next(iter(presets.values()), {})

    return preset.get(role) or fallback.get(role)


def get_map_colours(plot_characteristics):
    """
    Get the land and ocean colours for a map, taking each from the active
    colour preset unless plot characteristics set it explicitly.

    Parameters
    ----------
    plot_characteristics : dict
        Plot characteristics for the map

    Returns
    -------
    tuple of str
        Land and ocean colours
    """

    presets = get_colour_presets()
    preset = presets.get(plot_characteristics.get("colour_preset", ""), {})
    # a colour is never left empty - an unnamed (or unknown) preset still has
    # to give the map something to draw, so the first preset stands in
    fallback = preset or next(iter(presets.values()), {})
    land = plot_characteristics.get("land_polygon", {}).get("facecolor", "")
    ocean = plot_characteristics.get("ocean_polygon", {}).get("facecolor", "")

    return (
        land or preset.get("land") or fallback.get("land", ""),
        ocean or preset.get("ocean") or fallback.get("ocean", ""),
    )


def join(*args):
    """
    Join paths making sure they are all in the right direction
    """
    return os.path.join(*args).replace("\\", "/")

    
def correct_plot_type_name(plot_type):
    """
    Correct plot type name by replacing underscores with dashes for specific plot types.

    Parameters
    ----------
    plot_type : str
        Plot type

    Returns
    -------
    str
        Corrected plot type
    """
    
    # correct names
    if '_' in plot_type:
        from_format = '_'
        to_format = '-'
        return plot_type.replace(from_format, to_format)
    elif '-' in plot_type:
        from_format = '-'
        to_format = '_'
        return plot_type.replace(from_format, to_format)
    else:
        return plot_type
    
def deep_merge(dict1, dict2):
    """
    Merge dictionaries recursively to avoid values getting replaced

    Parameters
    ----------
    dict1 : dict
        First dictionary
    dict2 : dict
        Second dictionary

    Returns
    -------
        Merged dictionary
    """

    for key, value in dict2.items():
        if key in dict1 and isinstance(dict1[key], dict) and isinstance(value, dict):
            # if both values are dictionaries merge them recursively
            deep_merge(dict1[key], value)
        else:
            # replace or add the value
            dict1[key] = value

    return dict1


def expand_plot_characteristics(plot_characteristics, mode, engine=None):
    """
    Get values from active mode and expand generic plot characteristics

    Parameters
    ----------
    plot_characteristics : dict
        Plot characteristics dictionary
    mode : str
        Active mode
    engine : str, optional
        Engine whose block, nested in the mode block ("matplotlib" or "plotly"),
        is merged over it; the engine blocks are always removed

    Returns
    -------
    dict
        Plot characteristics dictionary
    """

    keys_to_remove = ["dashboard", "report", "library", "tests"]
    for plot_type in plot_characteristics:
        # get all keys
        plot_type_characteristics = plot_characteristics[plot_type]
        if mode in plot_type_characteristics:
            # the engine block is merged over the mode block before expanding, so that
            # its scalars and lists replace those of the mode (expanding twice would
            # join lists without their order and keep the mode's scalars)
            mode_characteristics = plot_type_characteristics[mode]
            engine_characteristics = {
                name: mode_characteristics.pop(name, {})
                for name in ["matplotlib", "plotly"]
            }
            deep_merge(mode_characteristics, engine_characteristics.get(engine, {}))
            for key, value in mode_characteristics.items():
                # if it already exists (under general settings), update values
                if key in plot_type_characteristics.keys():
                    # if it is a dict, merge general dictionary with and mode dictionary
                    if isinstance(plot_type_characteristics[key], dict):
                        plot_type_characteristics[key] = deep_merge(
                            plot_type_characteristics[key].copy(), value
                        )
                    # if it is a list, extend list removing duplicates
                    elif isinstance(plot_type_characteristics[key], list):
                        plot_type_characteristics[key] = list(
                            set(plot_type_characteristics[key] + value)
                        )
                # if it doesn't exist, create new key
                else:
                    plot_type_characteristics[key] = value
                # remove options from plot options if they do not apply to active mode
                if key == "plot_options":
                    if mode != "report":
                        if "obs" in value:
                            value.remove("obs")
                        if "individual" in value:
                            value.remove("individual")
                        # remove bias option in dashboard only for map plot type
                        # since we select the statistics from other dropdowns
                        if ("bias" in value) and (plot_type[:4] == "map"):
                            value.remove("bias")
                    plot_type_characteristics[key] = value

        # remove mode keys
        for key in keys_to_remove:
            plot_type_characteristics.pop(key, None)

    return plot_characteristics


def resolve_plots_or_preset(entries, presets, known_plot_types):
    """
    "report_plots"/"dashboard_plots" can hold either a literal list of plots
    or, as a single entry, the name of a preset from settings/report_plots.yaml
    (e.g. "standard"). This tells the two apart, used by Report.run() and by
    ProvConfiguration.check_validity()'s "dashboard_plots" fallback.

    A real, valid plot type always wins as itself even if a preset happens
    to share its name (nothing currently shipped does, but a user's own
    settings/report_plots.yaml could add one) - a literal plot type is what
    someone typing it almost certainly means.

    Parameters
    ----------
    entries : list of str
        Plots as given directly, or the sole preset name.
    presets : dict
        Loaded from settings/report_plots.yaml.
    known_plot_types : set of str
        Valid base plot types - settings/plot_characteristics.yaml's own
        top-level keys - checked against the single entry's "-"/"_"-delimited
        first part (its base plot type, stat and options stripped).

    Returns
    -------
    list or dict
        The preset's own plots (a plain list, or - for a "paradigm"-style
        preset - the dict of its separate summary/station lists) if `entries`
        named one; `entries` unchanged otherwise.
    """

    if len(entries) != 1:
        return entries

    base_plot_type = entries[0].split("-")[0].split("_")[0]
    if base_plot_type in known_plot_types:
        return entries

    if entries[0] not in presets:
        return entries

    return presets[entries[0]]


def pad_array(arr, length, pad_value=np.nan):
    """
    Pad array with pad value if its length is less than input length

    Parameters
    ----------
    arr : numpy.array
        Array to pad
    length : int
        Length the array will have after padding
    pad_value : int, float, optional
        Value to append if length is lesss than input length, by default np.nan

    Returns
    ------
    numpy.array
        Padded array
    """

    pad_size = max(0, length - len(arr))

    return np.pad(arr, (0, pad_size), constant_values=pad_value)


def get_machine():
    """
    Get machine where code is running

    Returns
    -------
    str
        Machine
    """

    # return github machine if tests are running in actions
    if os.getenv("GITHUB_ACTIONS") == "true":
        return "github"

    # get BSC machine name (if have one)
    machine = os.environ.get("BSC_MACHINE", None)

    # rename storage BSC machine
    if machine == "stg":
        machine = "storage5"

    # set current machine
    if machine is None:
        hostname = os.environ.get("HOSTNAME", "")

        # setup retrial system for getting ip address as occasionaly breaks
        retry = 0
        ip = None
        while True:
            try:
                ip = socket.gethostbyname(socket.gethostname())
                break
            except:
                if retry == 3:
                    break
                else:
                    retry += 1
                    time.sleep(1)
        if "bscearth" in hostname:
            machine = "workstation"
        elif ip == "84.88.185.205":
            machine = "oper"
        elif ip == "84.88.185.48":
            machine = "hub"
        else:
            machine = "local"

    return machine


class Tee:
    """
    Class to show interpolation output in terminal from notebook
    """

    def __init__(self, *streams):
        """
        Initialise the object

        Parameters
        ----------
        *streams : file-like objects
            One or more streams (e.g., sys.stdout, open file objects) where
            output should be duplicated
        """

        self.streams = streams

    def write(self, data):
        """
        Write data to all output streams

        Parameters
        ----------
        data : str
            The string to write to each stream
        """

        for s in self.streams:
            s.write(data)
            s.flush()

    def flush(self):
        """
        Flush all output streams ensuring that any buffered output is written immediately
        """

        for s in self.streams:
            s.flush()


def get_temporal_resolution_hours(resolution):
    """
    Get the approximate number of hours represented by a given temporal resolution string.

    Parameters
    ----------
    resolution : str
        One of the recognised temporal resolution strings (e.g. 'hourly', 'daily').

    Returns
    -------
    int
        Approximate number of hours spanned by one timestep of that resolution.
    """

    freq_map = {
        "hourly": 1,
        "hourly_instantaneous": 1,
        "3hourly": 3,
        "3hourly_instantaneous": 3,
        "6hourly": 6,
        "6hourly_instantaneous": 6,
        "daily": 24,
        "monthly": 24 * 30,
    }

    return freq_map[resolution]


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


def load_species_reference():
    """
    Load the species reference of Providentia: the species of the GHOST 1.6 standards, which
    give each species its matrix, units and limits whatever the GHOST version selected (also
    for data that is not from GHOST, e.g. gridded data), and the columns that satellites
    observe, which GHOST 1.6 does not have, from the GHOST 2.0 parameters: for each satellite
    of settings/available_inputs.yaml, the column of each species in its mapping of
    settings/satellites.yaml, found by its long name, written in data_type (e.g. NO2:
    data_type: nitrogen dioxide tropospheric column gives colno2trop)

    GHOST 1.6 is imported as GHOST_standards, replacing any version imported earlier, so the
    selected GHOST version has to be imported after calling this function.

    Raises
    ------
    ValueError
        If GHOST 2.0 has no parameter with the long name in data_type

    Returns
    -------
    dict
        Fields of each species that Providentia uses, with its BSC parameter name as key; its
        GHOST key (e.g. NO2 for sconcno2), which confs can use instead of the species name, is
        in ghost_key (for a satellite column, its key in GHOST 2.0, e.g. NO2_TROPCOL,
        so that NO2 still means the in situ species)
    """

    fields = [
        "ghost_key",
        "bsc_parameter_name",
        "long_parameter_name",
        "matrix",
        "standard_units",
        "units_quantity",
        "chemical_formula",
        "chemical_formula_charge",
        "extreme_lower_limit",
        "extreme_upper_limit",
        "minimum_resolution",
    ]

    species_reference = {
        speci: {field: param_dict[field] for field in fields}
        for speci, param_dict in load_ghost_species("1.6").items()
    }

    ghost_parameters = load_ghost_modules("parameters", ghost_version="2.0").standard_parameters
    ghost_key_by_long_name = {
        param_dict["long_parameter_name"]: ghost_key
        for ghost_key, param_dict in ghost_parameters.items()
    }

    # columns observed by each satellite
    available_inputs = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings", "available_inputs.yaml"))
    )
    satellite_settings = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings", "satellites.yaml"))
    )
    for satellite in available_inputs["available_observations"]["satellites"]:
        for speci, mapping in satellite_settings[satellite]["mapping"].items():
            if mapping["data_type"] not in ghost_key_by_long_name:
                raise ValueError(
                    f"The data_type of {speci} for {satellite} in settings/satellites.yaml "
                    f"('{mapping['data_type']}') is not the long name of a GHOST 2.0 parameter."
                )
            ghost_key = ghost_key_by_long_name[mapping["data_type"]]
            column = {**ghost_parameters[ghost_key], "ghost_key": ghost_key}
            species_reference[column["bsc_parameter_name"]] = {
                field: column[field] for field in fields
            }

    return species_reference


def load_ghost_modules(module_name, ghost_version="2.0"):
    """
    Load a file of the folder of a GHOST version (dependencies/GHOST_standards/<version>)
    from its path, so that it does not replace the GHOST standards imported as
    GHOST_standards (GHOST 2.0, e.g. its parameters, cannot be imported that way)

    Parameters
    ----------
    module_name : str
        Name of the file to load, without .py (e.g. parameters)
    ghost_version : str
        GHOST version whose folder holds the file

    Returns
    -------
    module
        Loaded module (e.g. with standard_parameters, for the GHOST 2.0 parameters)
    """

    module_spec = importlib.util.spec_from_file_location(
        f"ghost_{ghost_version.replace('.', '_')}_{module_name}",
        join(CURRENT_PATH, "dependencies", "GHOST_standards", ghost_version, f"{module_name}.py"),
    )
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    return module


def load_ghost_species(ghost_version):
    """
    Load the species of the GHOST standards of a version, as configuration.py imports them,
    replacing any version imported earlier as GHOST_standards

    Parameters
    ----------
    ghost_version : str
        GHOST version (e.g. 1.5)

    Returns
    -------
    dict
        Standard parameters of the version, with the BSC parameter names as keys, each with its
        GHOST key (e.g. NO2 for sconcno2) added as ghost_key, as the standards only have it as
        the key of their dictionary
    """

    # import GHOST standards
    sys.path = [path for path in sys.path if "dependencies/GHOST_standards/" not in path]
    sys.path.insert(1, join(CURRENT_PATH, "dependencies/GHOST_standards/{}".format(ghost_version)))
    if "GHOST_standards" in sys.modules:
        del sys.modules["GHOST_standards"]
    from GHOST_standards import standard_parameters

    return {
        param_dict["bsc_parameter_name"]: {**param_dict, "ghost_key": ghost_key}
        for ghost_key, param_dict in standard_parameters.items()
    }


def unit_conversion(initial_units, final_units, standard_parameter_speci):
    """
    Use unit_converter class to return conversion object from initial to final units.

    Parameters
    ----------
    initial_units : str
        Input units
    final_units : str
        Output units
    standard_parameter_speci : dict
        GHOST standard parameters dictionary

    Returns
    -------
    obj, str
        Conversion object or error
    """

    # if units are unitless, then no need for conversion (i.e. conversion factor = 1.0)
    if (final_units == "unitless") or (final_units == "-") or (final_units == "1"):
        return type(
            "UnitConverter",
            (object,),
            {"conversion_factor": 1.0, "output_standard_units": "unitless"},
        )

    # determine chemical formula of species
    if "chemical_formula_charge" in list(standard_parameter_speci.keys()):
        speci_chemical_formula = standard_parameter_speci["chemical_formula_charge"]
    else:
        speci_chemical_formula = standard_parameter_speci["chemical_formula"]

    # get input (model) quantity for conversion
    if ("units_quantity" in list(standard_parameter_speci.keys())) and (
        initial_units == standard_parameter_speci["standard_units"]
    ):
        initial_quantity = standard_parameter_speci["units_quantity"]
    else:
        conv_obj = UnitConverter(
            initial_units, initial_units, 1, species=speci_chemical_formula
        )
        initial_quantity = conv_obj.output_quantity

    # get output (observational) quantity for conversion
    if ("units_quantity" in list(standard_parameter_speci.keys())) and (
        final_units == standard_parameter_speci["standard_units"]
    ):
        final_quantity = standard_parameter_speci["units_quantity"]
    else:
        conv_obj = UnitConverter(
            final_units, final_units, 1, species=speci_chemical_formula
        )
        final_quantity = conv_obj.output_quantity

    # unit converter module does not produce conversion factor for temperature,
    # but both input and output units should be Kelvin (i.e. conversion factor = 1.0)
    # if input not in K then return error
    if final_quantity == "temperature":
        if initial_units == "K":
            return type(
                "UnitConverter",
                (object,),
                {"conversion_factor": 1.0, "output_standard_units": "K"},
            )
        else:
            error = "Error: Model units should be 'K', but are set as '{}'".format(
                initial_units
            )
            return error

    # initial and final quantities not equal (convert to observational units,
    # standard_temperature=293.15, standard_pressure=1013.25)
    if initial_quantity != final_quantity:
        # convert units
        input_units = {
            "temperature": "K",
            "pressure": "hPa",
            "molar_mass": "kg mol-1",
            initial_quantity: initial_units,
        }
        input_values = {
            "temperature": 293.15,
            "pressure": 1013.25,
            "molar_mass": get_molecular_mass(speci_chemical_formula),
            initial_quantity: 1.0,
        }
        conv_obj = UnitConverter(
            input_units,
            final_units,
            input_values,
            species=speci_chemical_formula,
            input_quantity=initial_quantity,
            output_quantity=final_quantity,
        )

    # same quantity conversion
    else:
        conv_obj = UnitConverter(
            initial_units,
            final_units,
            1.0,
            species=speci_chemical_formula,
            input_quantity=initial_quantity,
            output_quantity=final_quantity,
        )

    # return conversion object
    return conv_obj


def get_conversion_factor(initial_units, final_units, standard_parameter_speci):
    """
    Get conversion factor to convert from initial to final units.
    Convenience wrapper for unit_conversion function.

    Parameters
    ----------
    initial_units : str
        Input units
    final_units : str
        Output units
    standard_parameter_speci : dict
        GHOST standard parameters dictionary

    Returns
    -------
    float, str
        Conversion factor or error
    """

    conv_obj = unit_conversion(initial_units, final_units, standard_parameter_speci)
    return conv_obj.conversion_factor


def get_standard_units(initial_units, standard_parameter_speci):
    """
    Get standardised units for given initial units.
    Convenience wrapper for unit_conversion function.

    Parameters
    ----------
    initial_units : str
        Input units
    standard_parameter_speci : dict
        GHOST standard parameters dictionary

    Returns
    -------
    str
        Output standard units or error
    """

    conv_obj = unit_conversion(initial_units, initial_units, standard_parameter_speci)
    return conv_obj.output_standard_units


def is_same_or_view(child, parent):
    """
    Returns True if:
      - child *is* parent (same object)
      - child is a VIEW of parent (shares memory)
    Returns False if:
      - child is a COPY (no shared memory)
    """
    # Case 1: same object
    if child is parent:
        return True

    # Case 2: child is a view of parent
    if np.shares_memory(child, parent):
        return True

    # Otherwise: independent copy
    return False

def join_unique(values, separator=","):
    """
    Joins values into a separated string, collapsing to a single value if all are the same.

    Duplicates are only dropped when every value is identical. Otherwise all values are kept,
    in order, so that lists paired by position (e.g. network and species) stay aligned.

    Parameters
    ----------
    values : list
        Values to join (e.g. networks or species). Each one is converted to str.
    separator : str
        String to separate by

    Returns
    -------
    str
        The single value if all values are the same, otherwise all values joined by commas.
        An empty string if values is empty.
    """

    values = [str(v) for v in values]
    return values[0] if len(set(values)) == 1 else separator.join(values)


def to_datetime(date):
    """
    Converts a yyyymm, yyyymmdd or yyyymmddhh string to a datetime.
    A yyyymm date is taken as the first day of that month.

    Parameters
    ----------
    date : str
        Date string

    Returns
    -------
    datetime.datetime
        Parsed date
    """

    if len(date) == 6:
        date = f"{date}01"
    return datetime.datetime.strptime(date[:8], "%Y%m%d")


def file_in_date_range(file_date, start_date, end_date):
    """
    Checks if the period covered by a file overlaps [start_date, end_date).

    A yyyymm file date is taken to cover that whole month, and a yyyymmdd(hh) file date
    to cover that day. This keeps monthly files whose month starts before start_date
    (e.g. a 202310 file for start_date 20231021).

    Parameters
    ----------
    file_date : str
        Date in the file name, as yyyymm, yyyymmdd or yyyymmddhh
    start_date : str
        Start date (inclusive), as yyyymm or yyyymmdd, or "*" for no limit
    end_date : str
        End date (exclusive), as yyyymm or yyyymmdd, or "*" for no limit

    Returns
    -------
    bool
        True if the file period overlaps the date range
    """

    file_start = to_datetime(file_date)
    if len(file_date) == 6:
        # first day of the next month
        file_end = (file_start + datetime.timedelta(days=32)).replace(day=1)
    else:
        file_end = file_start + datetime.timedelta(days=1)

    if start_date != "*" and file_end <= to_datetime(start_date):
        return False
    if end_date != "*" and file_start >= to_datetime(end_date):
        return False
    return True
