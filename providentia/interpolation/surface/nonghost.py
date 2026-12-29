""" Non-GHOST surface observations for the Providentia interpolation. """

from netCDF4 import chartostring
import numpy as np

from surface import Surface


class NonGhost(Surface):
    """
    Surface observations of a non-GHOST network, with the station files in
    <nonghost_root>/<network>/<resolution>/<species>.
    """

    def __init__(self, network, resolution, nonghost_root):
        """
        Initiates the surface observations of one non-GHOST network.

        Parameters
        ----------
        network : str
            Network to handle, e.g. 'eea/eionet'.
        resolution : str
            Temporal resolution of the observations, e.g. 'hourly'.
        nonghost_root : str
            Root of the non-GHOST observational data.
        """

        super().__init__(f"{nonghost_root}/{network}/{resolution}")

    def read_references(self, obs_nc_root):
        """
        Read the references of the stations, from the first of station_reference,
        station_code and station_name that the file has.

        Parameters
        ----------
        obs_nc_root : netCDF4.Dataset
            Open station file.

        Returns
        -------
        numpy.ndarray
            Reference of each station.
        """

        if "station_reference" in obs_nc_root.variables:
            reference_obj = obs_nc_root["station_reference"]
        elif "station_code" in obs_nc_root.variables:
            reference_obj = obs_nc_root["station_code"]
        elif "station_name" in obs_nc_root.variables:
            reference_obj = obs_nc_root["station_name"]

        references = reference_obj[:]

        # join the characters of each reference when they are saved one by one
        if len(reference_obj.shape) == 2:
            if np.array([references[0]]).dtype == np.dtype(object):
                references = np.array(["".join(val) for val in references])
            else:
                references = chartostring(references)

        return references
