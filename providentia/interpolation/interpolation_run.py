""" Script run by each interpolation task, for one month of one species, model and network. """

import os
import pathlib
import sys
import time
import traceback

# first in the path, so that the task runs the code of the folder of this script
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from providentia.auxiliar import join
from providentia.interpolation.interpolation import PROVIDENTIA_ROOT

sys.path.append(str(pathlib.Path(__file__).resolve().parent / "satellites"))
sys.path.append(str(pathlib.Path(__file__).resolve().parent / "surface"))
from satellite import get_satellite, satellite_sensors_settings
from surface import get_surface


def read_submission_settings(job_id):
    """
    Read the settings that an interpolation task needs and does not receive as arguments, from
    the management log of the submission.

    Parameters
    ----------
    job_id : str
        Id of the submission, which gives the name of the log.

    Returns
    -------
    dict
        Value of each setting.
    """

    # read the management log of the submission
    submission_file = join(
        PROVIDENTIA_ROOT,
        "logs/interpolation/management_logs",
        f"{job_id}.out",
    )
    with open(submission_file, "r") as f:
        submission_file_txt = f.read().split()

    # join unclosed lists together in 1 element
    submission_file_txt_joined = []
    cur = ""
    n = 0
    for t in submission_file_txt:
        cur += " " + t if cur else t
        n += t.count("[") - t.count("]")
        if n == 0:
            submission_file_txt_joined.append(cur)
            cur = ""

    # get configuration variables from the management_logs
    settings = {}
    for variable_key in [
        "ghost_version",
        "forecast",
        "interp_spinup_timesteps",
        "interp_model_downsampling",
        "interp_model_upsampling",
        "interp_n_neighbours",
        "processing_level",
        "processing_type",
        "interp_reverse_vertical_orientation",
        "interp_cleanup",
        "mod_root",
        "ghost_root",
        "mod_to_interp_root",
        "nonghost_root",
    ]:
        variable_val_idx = submission_file_txt_joined.index(variable_key + ":") + 1
        variable_val = submission_file_txt_joined[variable_val_idx]
        # make sure that boolean, None and lists are set correctly
        literals = {"true": True, "false": False, "none": None, "[]": []}
        if variable_val.lower() in literals:
            settings[variable_key] = literals[variable_val.lower()]
        else:
            settings[variable_key] = variable_val

    return settings


if __name__ == "__main__":
    # time start of yearmonth interpolation
    interpolation_start = time.time()

    # get arguments passed from submittal script --> put into dict
    submit_args = {
        "prov_mod_code": sys.argv[1],
        "model_temporal_resolution": sys.argv[2],
        "mod_speci_to_process": sys.argv[3],
        "network_to_interpolate_against": sys.argv[4],
        "temporal_resolution_to_output": sys.argv[5],
        "yearmonth": sys.argv[6],
        "speci_to_process": sys.argv[7],
        "job_id": sys.argv[8],
    }

    # send the prints to the log file of the task, writing each line as it is printed, so that
    # the log is not lost if the task is killed
    log_root = join(
        PROVIDENTIA_ROOT,
        "logs/interpolation/interpolation_logs",
        submit_args["prov_mod_code"],
        submit_args["speci_to_process"],
        submit_args["network_to_interpolate_against"],
        submit_args["temporal_resolution_to_output"],
        submit_args["yearmonth"],
    )
    sys.stdout = open(f"{log_root}.out", "w", buffering=1)
    print("STARTING INTERPOLATION")

    try:
        # get the rest of the settings from the management log
        settings = read_submission_settings(submit_args["job_id"])

        # initialise the interpolation to the orbits of a satellite
        if submit_args["network_to_interpolate_against"] in satellite_sensors_settings:
            EI = get_satellite(
                submit_args["network_to_interpolate_against"],
                submit_args["speci_to_process"],
                settings["nonghost_root"],
                settings["processing_level"],
                settings["processing_type"],
            )
        # or to the stations of a surface network
        else:
            EI = get_surface(
                submit_args["network_to_interpolate_against"],
                submit_args["temporal_resolution_to_output"],
                settings["ghost_root"],
                settings["nonghost_root"],
                settings["ghost_version"],
            )
        EI.set_up_task(submit_args, settings)

        # read model domain information
        EI.get_model_information()

        # create polygon along edge of model domain
        EI.create_grid_domain_edge_polygon()

        # get necessary data objects from the observational file
        EI.get_observational_objects()

        # get unit conversion factor of the model data and the extreme limits of the species
        # in the units of the observations
        EI.get_conversion_factors()

        # get interpolation weights of model grid to observational stations
        # (using inverse distance weighting interpolation)
        # this must be done before get_monthly_model_data(), as it determines which
        # (small) subset of model gridcells need to be read/stored per month, avoiding
        # holding the full model grid in memory
        EI.get_interpolation_weights()

        # read relevant monthly model data into memory
        EI.get_monthly_model_data()

        # write out netCDF for yearmonth, interpolating model data to surface observational stations
        EI.write_netCDF()

        # remove non-inteprolated model files used for interpolation
        if EI.interp_cleanup:
            EI.cleanup()

        # get total time of interpolation
        interpolation_time = time.time() - interpolation_start

        print(interpolation_time / 60.0)
        process_code = 0

    # caught error in process, stopped with sys.exit(1)
    except SystemExit as error:
        process_code = error.code

    # uncaught error in process
    except Exception:
        traceback.print_exc(file=sys.stdout)
        process_code = 2

    # add the outcome of the task to the name of the log file, as the submission checks it
    sys.stdout.close()
    os.rename(f"{log_root}.out", f"{log_root}_{process_code}.out")
