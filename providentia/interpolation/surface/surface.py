""" Surface observations (stations) for the Providentia interpolation. """

import glob

from netCDF4 import Dataset
import numpy as np

from interp_aux import check_for_ghost


class Surface:
    """
    Parent class for surface observations.

    Finds the station files of a network, which have the same names in every
    network (<species>_<yearmonth>*.nc), and reads their stations. The folder
    of the files and how the references of the stations are saved are different
    for GHOST and non-GHOST networks and are therefore set by the child classes
    (ghost.py and nonghost.py).
    """

    def __init__(self, network_dir):
        """
        Initiates the surface observations of one network.

        Parameters
        ----------
        network_dir : str
            Folder with one folder of station files per species, for the
            resolution to process.
        """

        self.network_dir = network_dir

    def get_files_pattern(self, species, yearmonth=None):
        """
        Get the search pattern (glob) of the station files of a species.

        Parameters
        ----------
        species : str
            Species name, e.g. 'sconco3'.
        yearmonth : str, optional
            Month of the files, e.g. '201801'. All months if not given.

        Returns
        -------
        str
            Search pattern of the station files.
        """

        file_start = f"{species}_{yearmonth}" if yearmonth else species

        return f"{self.network_dir}/{species}/{file_start}*.nc"

    def find_obs_files(self, species, yearmonth=None):
        """
        Find the station files of a species.

        Parameters
        ----------
        species : str
            Species name, e.g. 'sconco3'.
        yearmonth : str, optional
            Month of the files, e.g. '201801'. All months if not given.

        Returns
        -------
        list of str
            Paths of the station files, in no particular order.
        """

        return glob.glob(self.get_files_pattern(species, yearmonth))

    def get_file_date(self, file_path, species):
        """
        Get the date in the name of a station file.

        Parameters
        ----------
        file_path : str
            Path of the station file, e.g. '.../sconco3/sconco3_201801.nc'.
        species : str
            Species name, e.g. 'sconco3'.

        Returns
        -------
        str
            Date as written in the file name, e.g. '201801'.
        """

        return file_path.split(f"{species}_")[-1].split("_")[0].split(".nc")[0]

    def get_units(self, obs_file, species):
        """
        Get the units of a species in a station file.

        Parameters
        ----------
        obs_file : str
            Path of the station file.
        species : str
            Species name, e.g. 'sconco3'.

        Returns
        -------
        str
            Units of the species, e.g. 'nmol mol-1'.
        """

        with Dataset(obs_file) as obs_nc_root:
            return obs_nc_root[species].units

    def read_stations(self, obs_file):
        """
        Read the references and coordinates of the stations of a file.

        Sets references, lons and lats, only with the stations that have a
        reference and valid coordinates.

        Parameters
        ----------
        obs_file : str
            Path of the station file.

        Returns
        -------
        numpy.ndarray
            References of the stations dropped as they have no valid
            coordinates.
        """

        with Dataset(obs_file) as obs_nc_root:
            references = self.read_references(obs_nc_root)
            lons, lats = self.read_coordinates(obs_nc_root)

        # drop the stations with "nan" as reference (padding in some non-GHOST files)
        named_inds = np.array(
            [ref_ii for ref_ii, ref in enumerate(references) if ref.lower() != "nan"]
        )
        references = references[named_inds]
        lons = lons[named_inds]
        lats = lats[named_inds]

        # drop the stations with a reference but no valid coordinates (in some non-GHOST files)
        valid_coords = np.isfinite(lons) & np.isfinite(lats)
        self.references = references[valid_coords]
        self.lons = lons[valid_coords]
        self.lats = lats[valid_coords]

        return references[~valid_coords]

    def read_coordinates(self, obs_nc_root):
        """
        Read the coordinates of the stations and their units.

        Parameters
        ----------
        obs_nc_root : netCDF4.Dataset
            Open station file.

        Returns
        -------
        tuple of numpy.ndarray
            Longitudes and latitudes, with masked values as NaN.
        """

        if "latitude" in obs_nc_root.variables:
            lon_obj = obs_nc_root["longitude"]
            lat_obj = obs_nc_root["latitude"]
        else:
            lon_obj = obs_nc_root["lon"]
            lat_obj = obs_nc_root["lat"]

        self.lon_units = lon_obj.units
        self.lat_units = lat_obj.units

        return np.ma.filled(lon_obj[:], np.nan), np.ma.filled(lat_obj[:], np.nan)


def get_surface(network, resolution, ghost_root, nonghost_root, ghost_version):
    """
    Get the surface observation handler of one network and resolution.

    Parameters
    ----------
    network : str
        Network to handle, e.g. 'EBAS' or 'eea/eionet'.
    resolution : str
        Temporal resolution of the observations, e.g. 'hourly'.
    ghost_root : str
        Root of the GHOST observational data.
    nonghost_root : str
        Root of the non-GHOST observational data.
    ghost_version : str
        GHOST version of the observations, only used with GHOST networks.

    Returns
    -------
    Surface
        Handler (child class instance) of the network.
    """

    if check_for_ghost(network):
        from ghost import Ghost

        return Ghost(network, resolution, ghost_root, ghost_version)

    from nonghost import NonGhost

    return NonGhost(network, resolution, nonghost_root)
