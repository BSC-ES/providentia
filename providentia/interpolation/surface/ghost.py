""" GHOST surface observations for the Providentia interpolation. """

from surface import Surface


class Ghost(Surface):
    """
    Surface observations of a GHOST network, with the station files in
    <ghost_root>/<network>/<ghost_version>/<resolution>/<species>.
    """

    def __init__(self, network, resolution, ghost_root, ghost_version):
        """
        Initiates the surface observations of one GHOST network.

        Parameters
        ----------
        network : str
            Network to handle, e.g. 'EBAS'.
        resolution : str
            Temporal resolution of the observations, e.g. 'hourly'.
        ghost_root : str
            Root of the GHOST observational data.
        ghost_version : str
            GHOST version of the observations, e.g. '1.6'.
        """

        super().__init__(f"{ghost_root}/{network}/{ghost_version}/{resolution}")

    def read_references(self, obs_nc_root):
        """
        Read the references of the stations and their attributes.

        Parameters
        ----------
        obs_nc_root : netCDF4.Dataset
            Open station file.

        Returns
        -------
        numpy.ndarray
            Reference of each station.
        """

        reference_obj = obs_nc_root["station_reference"]
        self.reference_units = reference_obj.units
        self.reference_standard_name = reference_obj.standard_name
        self.reference_long_name = reference_obj.long_name
        self.reference_description = reference_obj.description

        return reference_obj[:]

    def read_coordinates(self, obs_nc_root):
        """
        Read the coordinates of the stations and their attributes.

        Parameters
        ----------
        obs_nc_root : netCDF4.Dataset
            Open station file.

        Returns
        -------
        tuple of numpy.ndarray
            Longitudes and latitudes, with masked values as NaN.
        """

        lon_obj = obs_nc_root["longitude"]
        self.lon_standard_name = lon_obj.standard_name
        self.lon_long_name = lon_obj.long_name
        self.lon_description = lon_obj.description

        lat_obj = obs_nc_root["latitude"]
        self.lat_standard_name = lat_obj.standard_name
        self.lat_long_name = lat_obj.long_name
        self.lat_description = lat_obj.description

        return super().read_coordinates(obs_nc_root)
