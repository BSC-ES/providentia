""" Script run by each interpolation task, for one month of one species, model and network. """

import pathlib
import sys
import time
import traceback

# first in the path, so that the task runs the code of the folder of this script
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from providentia.interpolation.interpolation import Interpolation, create_output_logfile


if __name__ == "__main__":
    try:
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

        # initialise Interpolation object
        EI = Interpolation(submit_args)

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

        # return valid process logfile (0)
        EI.log_file_str += str((time.time() - interpolation_start) / 60.0)
        create_output_logfile(0, EI.log_file_str, submit_args)

    # write error log file if have uncaught internal error
    except Exception:
        log_file_str = "STARTING INTERPOLATION\n"
        log_file_str += str(traceback.format_exc())
        create_output_logfile(2, log_file_str, submit_args)
