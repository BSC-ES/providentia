""" GHOST surface observations for the Providentia interpolation. """

from providentia.auxiliar import load_ghost_species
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

        self.ghost_version = ghost_version

    def get_species_fields(self, species):
        """
        Get the fields of a species (e.g. its standard units and extreme limits): those of the
        GHOST version if it has the species, those of the species reference otherwise. The
        matrix and the GHOST key are always the reference's.

        Parameters
        ----------
        species : str
            Species name, e.g. 'sconco3'.

        Returns
        -------
        dict
            Fields of the species.
        """

        # the reference imports GHOST 1.6, so the version has to be loaded after it
        species_fields = super().get_species_fields(species)
        ghost_species = load_ghost_species(self.ghost_version)
        if species in ghost_species:
            for field in species_fields:
                if field not in ["matrix", "ghost_key"]:
                    species_fields[field] = ghost_species[species][field]

        return species_fields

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
        self.obs_lon_standard_name = lon_obj.standard_name
        self.obs_lon_long_name = lon_obj.long_name
        self.obs_lon_description = lon_obj.description

        lat_obj = obs_nc_root["latitude"]
        self.obs_lat_standard_name = lat_obj.standard_name
        self.obs_lat_long_name = lat_obj.long_name
        self.obs_lat_description = lat_obj.description

        return super().read_coordinates(obs_nc_root)

    def write_stations(self, root_grp):
        """
        Create and fill the variables of the stations in the interpolated file:
        station_reference, longitude and latitude, with the attributes of the
        GHOST file.

        Needs read_stations to be run before.

        Parameters
        ----------
        root_grp : netCDF4.Dataset
            Interpolated file, open and with the dimension station.
        """

        super().write_stations(root_grp)

        station_reference_var = root_grp["station_reference"]
        station_reference_var.standard_name = self.reference_standard_name
        station_reference_var.long_name = self.reference_long_name
        station_reference_var.units = self.reference_units
        station_reference_var.description = self.reference_description

        longitude_var = root_grp["longitude"]
        longitude_var.standard_name = self.obs_lon_standard_name
        longitude_var.units = self.obs_lon_units
        longitude_var.long_name = self.obs_lon_long_name
        longitude_var.description = self.obs_lon_description

        latitude_var = root_grp["latitude"]
        latitude_var.standard_name = self.obs_lat_standard_name
        latitude_var.units = self.obs_lat_units
        latitude_var.long_name = self.obs_lat_long_name
        latitude_var.description = self.obs_lat_description
