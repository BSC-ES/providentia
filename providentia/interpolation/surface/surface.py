""" Surface observations (stations) for the Providentia interpolation. """

import glob

from netCDF4 import Dataset
import numpy as np
from packaging.version import Version
import pyproj
import scipy
from scipy.spatial import cKDTree
from shapely.geometry import Point

from interpolation_aux import check_for_ghost
from providentia.auxiliar import load_species_reference
from providentia.interpolation.interpolation import Interpolation


class Surface(Interpolation):
    """
    Parent class for the interpolation to surface observations.

    Finds the station files of a network, which have the same names in every
    network (<species>_<yearmonth>*.nc), reads their stations, gets the weights
    to interpolate a model to them and writes them in the interpolated file. The
    folder of the files and how the references of the stations are saved are
    different for GHOST and non-GHOST networks and are therefore set by the
    child classes (ghost.py and nonghost.py).

    The submission only uses it to find the station files, without a task. An
    interpolation task runs set_up_task and the steps of Interpolation too.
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

        super().__init__()

        self.network_dir = network_dir

    def set_up_task(self, submit_args, settings):
        """
        Sets up the interpolation task and gets the fields of the species, with its lower/upper
        limits.

        Parameters
        ----------
        submit_args : dict
            Dictionary of job submission parameters.
        settings : dict
            Settings of the submission, from read_submission_settings.
        """

        super().set_up_task(submit_args, settings)

        self.standard_parameter_speci = self.get_species_fields(
            self.original_mod_speci_to_process
        )
        self.GHOST_speci_lower_limit = self.standard_parameter_speci[
            "extreme_lower_limit"
        ]
        self.GHOST_speci_upper_limit = self.standard_parameter_speci[
            "extreme_upper_limit"
        ]

    def get_observational_objects(self):
        """Read the units and the stations of the station file to interpolate to."""

        # get relevant observational file, and the one to take the units from
        obs_file = self.find_obs_files(self.obs_speci_to_process, self.yearmonth)[0]
        units_file = self.find_units_file(
            obs_file,
            self.obs_speci_to_process,
            self.original_mod_speci_to_process,
            self.yearmonth,
        )

        # get measured observational variable units
        # if are interpolating between species, and have no observational file to get units from,
        # then take from GHOST standards
        if units_file is None:
            self.obs_units = self.standard_parameter_speci["standard_units"]
        # otherwise take from the observational file of the species of the model
        else:
            self.obs_units = self.get_units(
                units_file, self.original_mod_speci_to_process
            )

        # read the stations
        dropped_references = self.read_stations(obs_file)
        if len(dropped_references) > 0:
            self.log_file_str += "{} stations dropped as they have no valid longitude/latitude: {}\n".format(
                len(dropped_references), ", ".join(dropped_references)
            )

    def get_interpolation_weights(self):
        """
        Get the weights of the model gridcells around each station, and the gridcells that
        have to be read.
        """

        self.n_nearest_neighbour_inverse_distance_weights(
            self.mod_lons_centre,
            self.mod_lats_centre,
            self.model_grid_outline_poly,
            int(self.interp_n_neighbours),
        )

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

    def get_species_fields(self, species):
        """
        Get the fields of a species (e.g. its standard units and extreme limits), from the
        species reference.

        Parameters
        ----------
        species : str
            Species name, e.g. 'sconco3'.

        Returns
        -------
        dict
            Fields of the species.
        """

        return load_species_reference()[species]

    def find_units_file(self, obs_file, obs_species, species, yearmonth):
        """
        Find the station file to take the units from. When interpolating between species (e.g.
        sconcno2@sconco3) it is the one of the species of the model, not of the observations.

        Parameters
        ----------
        obs_file : str
            Path of the station file of obs_species.
        obs_species : str
            Species of the observations, e.g. 'sconco3'.
        species : str
            Species of the model, e.g. 'sconcno2'.
        yearmonth : str
            Month of the files, e.g. '201801'.

        Returns
        -------
        str or None
            Path of the station file, None if the species of the model has no file.
        """

        if species == obs_species:
            return obs_file

        species_files = self.find_obs_files(species, yearmonth)

        return species_files[0] if species_files else None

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

        Sets station_references, obs_lons and obs_lats, only with the stations that have a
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
        self.station_references = references[valid_coords]
        self.obs_lons = lons[valid_coords]
        self.obs_lats = lats[valid_coords]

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

        self.obs_lon_units = lon_obj.units
        self.obs_lat_units = lat_obj.units

        return np.ma.filled(lon_obj[:], np.nan), np.ma.filled(lat_obj[:], np.nan)

    def n_nearest_neighbour_inverse_distance_weights(
        self, mod_lons_centre, mod_lats_centre, model_grid_outline_poly, n_neighbours
    ):
        """
        Calculate N nearest neighbour inverse distance weights (and indices) of model gridcells centres
        from an array of geographic observational station coordinates. Both observational and model geographic
        longitude/latitude coordinates are first converted to cartesian ECEF (Earth Centred, Earth Fixed)
        coordinates, before calculating distances. Weights returned for obervational stations not contained
        within model grid extents are all zero.

        Sets inverse_dists, the weights per station and neighbour, and subset_rows and subset_cols,
        the row and column of each neighbour in the model grid. Needs read_stations to be run before.

        Parameters
        ----------
        mod_lons_centre : numpy.ndarray
            Longitudes of the model gridcell centres (2D).
        mod_lats_centre : numpy.ndarray
            Latitudes of the model gridcell centres (2D).
        model_grid_outline_poly : shapely.geometry.Polygon
            Outline of the model grid.
        n_neighbours : int
            Number of nearest gridcells to use per station.
        """

        # for each pair of observational station geographic coordinates, test if station is inside model grid
        obs_inside_model_grid = np.array(
            [
                model_grid_outline_poly.contains(Point(obs_lon, obs_lat))
                for obs_lon, obs_lat in zip(self.obs_lons, self.obs_lats)
            ]
        )

        # flatten model centre lon/lat arrays
        # generate equal length altitude arrays
        obs_alts = np.zeros(len(self.obs_lons))
        flat_mod_lons_centre = mod_lons_centre.ravel()
        flat_mod_lats_centre = mod_lats_centre.ravel()
        flat_mod_alts = np.zeros(len(flat_mod_lats_centre))

        # convert observational/model geographic longitude/latitude coordinates to cartesian ECEF (Earth Centred,
        # Earth Fixed) coordinates, assuming WGS84 datum and ellipsoid, and that all heights = 0.
        # ECEF coordiantes represent positions (in meters) as X, Y, Z coordinates, approximating the earth surface
        # as an ellipsoid of revolution.
        # This conversion is for the subsequent calculation of euclidean distances of the model gridcell centres
        # from each observational station.
        # Defining the distance between two points on the earth's surface as simply the euclidean distance
        # between the two lat/lon pairs could lead to inaccurate results depending on the distance
        # between two points (i.e. 1 deg. of longitude varies with latitude).
        if Version(pyproj.__version__) >= Version("2.0.0"):
            lla = {"proj": "latlong", "ellps": "WGS84", "datum": "WGS84"}
            ecef = {"proj": "geocent", "ellps": "WGS84", "datum": "WGS84"}
            transformer = pyproj.Transformer.from_crs(lla, ecef)
            obs_x, obs_y, obs_z = transformer.transform(
                self.obs_lons, self.obs_lats, obs_alts, radians=False
            )
            mod_x, mod_y, mod_z = transformer.transform(
                flat_mod_lons_centre, flat_mod_lats_centre, flat_mod_alts, radians=False
            )
        else:
            lla = pyproj.Proj(proj="latlong", ellps="WGS84", datum="WGS84")
            ecef = pyproj.Proj(proj="geocent", ellps="WGS84", datum="WGS84")
            obs_x, obs_y, obs_z = pyproj.transform(
                lla, ecef, self.obs_lons, self.obs_lats, obs_alts, radians=False
            )
            mod_x, mod_y, mod_z = pyproj.transform(
                lla,
                ecef,
                flat_mod_lons_centre,
                flat_mod_lats_centre,
                flat_mod_alts,
                radians=False,
            )

        # stack converted cartesian coordinates for preparation of calculation of nearest neighbour distances
        # using Scipy cKDTree
        obs_lonlat = np.column_stack((obs_x, obs_y, obs_z))
        mod_lonlat = np.column_stack((mod_x, mod_y, mod_z))

        # generate cKDtree
        tree = cKDTree(mod_lonlat)

        # get n-neighbour nearest distances/indices (ravel form) of model gridcell centres from each observational station
        if Version(scipy.__version__) < Version("1.6.0"):
            dists, idx = tree.query(obs_lonlat, k=n_neighbours)
        else:
            dists, idx = tree.query(
                obs_lonlat, k=n_neighbours, workers=-1
            )

        # for n neighbours == 1, do reshaping of array so doesn't break
        if len(dists.shape) == 1:
            dists = np.reshape(dists, (dists.shape[0], 1))
            idx = np.reshape(idx, (idx.shape[0], 1))

        # if any dists are < 1m, then set as 1m (i.e. very small distance), to avoid issue calculating weight
        dists[dists < 1.0] = 1.0

        # get nearest neighbour indices
        mod_n_cols = mod_lons_centre.shape[1]
        nearest_neighbour_inds = np.column_stack(
            (idx // mod_n_cols, idx % mod_n_cols)
        )

        # take the reciprocals of the nearest neighbours distances from the observational points
        self.inverse_dists = np.reciprocal(dists)

        # set reciprocal distances for all observational points outside model grid extent to be 0
        self.inverse_dists[~obs_inside_model_grid, :] = 0.0

        # flatten the (row, col) grid indices of every neighbour needed by every station into
        # two parallel 1D arrays. These are the only model gridcells that are ever read from
        # a monthly file, meaning the full model grid never needs to be held in memory - only
        # the (small) set of gridcells surrounding observational stations.
        self.subset_rows = nearest_neighbour_inds[:, :n_neighbours].ravel()
        self.subset_cols = nearest_neighbour_inds[:, n_neighbours:].ravel()

    def write_stations(self, root_grp):
        """
        Create and fill the variables of the stations in the interpolated file:
        station_reference, longitude and latitude.

        Needs read_stations to be run before.

        Parameters
        ----------
        root_grp : netCDF4.Dataset
            Interpolated file, open and with the dimension station.
        """

        station_reference_var = root_grp.createVariable(
            "station_reference", str, ("station")
        )
        station_reference_var[:] = self.station_references

        longitude_var = root_grp.createVariable("longitude", "f8", ("station"))
        longitude_var.axis = "X"
        longitude_var[:] = self.obs_lons

        latitude_var = root_grp.createVariable("latitude", "f8", ("station"))
        latitude_var.axis = "Y"
        latitude_var[:] = self.obs_lats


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
