""" Satellite observation sensors for the Providentia interpolation. """

import os

import yaml

# get current path and providentia root path
CURRENT_PATH = os.path.abspath(os.path.dirname(__file__))
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-3])


# load the defined satellite sensors settings
satellite_sensors_settings = yaml.safe_load(
    open(os.path.join(PROVIDENTIA_ROOT, "settings", "satellites.yaml"))
)


class Satellites:
    """
    Parent class for satellite observation sensors.

    Reads the sensor settings (path, species mapping) from
    settings/satellites.yaml, builds the search pattern of the orbit files
    from the path, and defines the interface that every satellite sensor
    child class has to implement. The file naming conventions of the orbit
    files are specific to each sensor and are therefore implemented by the
    sensor child classes (e.g. tropomi.py).

    The steps to interpolate a model to the satellite are only defined here, and
    not implemented yet: read_pixels, interpolate_model_to_pixels,
    apply_averaging_kernel, aggregate_pixels and write_pixels, in this order.
    They are described in https://github.com/BSC-ES/providentia/issues/1011, and
    MAPIES, the BSC package to process satellite data, already does most of them.
    """

    def __init__(self, sensor, species, nonghost_root, processing_level, processing_type):
        """
        Initiates a satellite observation sensor for one species.

        Parameters
        ----------
        sensor : str
            Satellite sensor to handle, e.g. 'tropomi'. Must be a top-level
            key of settings/satellites.yaml.
        species : str
            GHOST key of the species to process, e.g. 'NO2'. Must be a key
            of the sensor's species mapping.
        nonghost_root : str
            Root of the non-GHOST observational data, below which the orbit
            files are in satellite/.
        processing_level : str
            Processing level of the satellite observations, e.g. L2.
        processing_type : str
            Processing type of the satellite observations, e.g. OFFL.
        """

        self.sensor = sensor
        self.species = species

        if sensor not in satellite_sensors_settings:
            raise ValueError(
                "Satellite sensor '{}' is not defined in settings/satellites.yaml.".format(
                    sensor
                )
            )

        # search pattern of the sensor's orbit files below the satellite observation root,
        # with the placeholders {processing_level}, {species} and {processing_type}
        self.path = satellite_sensors_settings[sensor]["path"]

        # satellite product directory of the species
        mapping = satellite_sensors_settings[sensor].get(
            "mapping", {}
        )
        if species not in mapping:
            raise ValueError(
                "Species '{}' has no satellite product directory defined for satellite sensor '{}'.".format(
                    species, sensor
                )
            )
        self.satellite_species = mapping[species]["species"]

        # search pattern (glob) of the orbit files of the species, e.g.
        # <nonghost_root>/satellite/s5p/tropomi/l2/NO2/OFFL/v*/*.nc
        self.obs_files_pattern = os.path.join(
            nonghost_root,
            "satellite",
            self.path.format(
                processing_level=processing_level.lower(),
                species=self.satellite_species,
                processing_type=processing_type,
            ),
        )

    def parse_filename(self, filename):
        """
        Parse the file name of a satellite orbit file into its components.

        To be implemented by the sensors child classes.

        Parameters
        ----------
        filename : str
            Basename (or full path) of a satellite orbit file.

        Returns
        -------
        dict or None
            Dictionary with the file name components, or None if the file
            name does not follow the sensors naming convention.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'parse_filename'."
        )

    def find_obs_files(self):
        """
        Find all satellite orbit files of the sensors species matching the
        search pattern of the orbit files (obs_files_pattern).

        To be implemented by the sensors child classes.

        Returns
        -------
        orbit file paths : list of str
            Paths of the orbit files.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'find_obs_files'."
        )

    def read_pixels(self, orbit_file, start_date, end_date):
        """
        Read the pixels of an orbit file, keeping only those measured within the
        dates and with enough quality (for TROPOMI NO2, qa_value >= 0.75).

        To be implemented by the sensors child classes. MAPIES does it in
        TROPOMIInterpolation._model_comparison_precise_single_freq.

        Parameters
        ----------
        orbit_file : str
            Path of the orbit file.
        start_date : datetime.datetime
            Start of the period to read.
        end_date : datetime.datetime
            End of the period to read (exclusive).

        Returns
        -------
        pixels : xarray.Dataset
            Time, longitude, latitude and column of each pixel, with what is
            needed to apply its averaging kernel (the kernel, the air mass
            factors, the surface pressure and the pressure levels).
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'read_pixels'."
        )

    def interpolate_model_to_pixels(self, pixels, model_files):
        """
        Get the vertical profile of the model at the time and place of each pixel.

        To be implemented by the sensors child classes. MAPIES does it in
        interp_model_to_sat_pixels, only in space: it takes the pixels within
        half a model timestep, without interpolating in time.

        Parameters
        ----------
        pixels : xarray.Dataset
            Pixels given by read_pixels.
        model_files : list of str
            Paths of the model files of the species (3D field). The pressure of
            the model levels is in the files of p of the same model.

        Returns
        -------
        profiles : xarray.Dataset
            Concentration and pressure of the model per level and pixel.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'interpolate_model_to_pixels'."
        )

    def apply_averaging_kernel(self, pixels, profiles):
        """
        Get the column of the model as the satellite would see it: the profile of
        the model as partial columns, moved to the layers of the satellite
        conserving the mass, times the averaging kernel of the pixel and summed
        up to the tropopause. The kernels are never interpolated nor averaged.

        To be implemented by the sensors child classes. MAPIES does it in
        unit_conversion, calculate_pressure_levels, rebin_all_pixels and
        calculating_ak_in_troposphere.

        Parameters
        ----------
        pixels : xarray.Dataset
            Pixels given by read_pixels.
        profiles : xarray.Dataset
            Profiles given by interpolate_model_to_pixels.

        Returns
        -------
        columns : numpy.ndarray
            Column of the model per pixel, in the units of the satellite.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'apply_averaging_kernel'."
        )

    def aggregate_pixels(self, pixels, columns, mod_lons_centre, mod_lats_centre):
        """
        Average the columns of the satellite and of the model on the grid and the
        timesteps of the model, with the same pixels and weights in both.

        To be implemented by the sensors child classes. MAPIES does it in the
        method aggregate of its grids (RegularGrid and RotatedGrid).

        Parameters
        ----------
        pixels : xarray.Dataset
            Pixels of all the orbits, given by read_pixels.
        columns : numpy.ndarray
            Columns of the model given by apply_averaging_kernel.
        mod_lons_centre : numpy.ndarray
            Longitudes of the model gridcell centres (2D).
        mod_lats_centre : numpy.ndarray
            Latitudes of the model gridcell centres (2D).

        Returns
        -------
        aggregated : xarray.Dataset
            Columns of the satellite and of the model and number of pixels, per
            timestep and gridcell. Without pixels, both columns are NaN.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'aggregate_pixels'."
        )

    def write_pixels(self, aggregated, output_file):
        """
        Write the averages of the satellite and of the model.

        To be implemented by the sensors child classes. MAPIES does it in
        MapiesSaver.to_netCDF_gridded_regular_precise_MC and
        MapiesSaver.to_netCDF_gridded_rotated_precise_MC.

        Parameters
        ----------
        aggregated : xarray.Dataset
            Averages given by aggregate_pixels.
        output_file : str
            Path of the file to write.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'write_pixels'."
        )


def get_satellite(sensor, species, nonghost_root, processing_level, processing_type):
    """
    Get the satellite observation handler of one satellite sensor and species.

    Parameters
    ----------
    sensor : str
        Satellite sensor to handle, e.g. 'tropomi'.
    species : str
        GHOST key of the species to process, e.g. 'NO2'.
    nonghost_root : str
        Root of the non-GHOST observational data.
    processing_level : str
        Processing level of the satellite observations, e.g. L2.
    processing_type : str
        Processing type of the satellite observations, e.g. OFFL.

    Returns
    -------
    handler : Satellites
        Handler (child class instance) of the satellite sensor.
    """
    if sensor == "tropomi":
        from tropomi import Tropomi

        return Tropomi(sensor, species, nonghost_root, processing_level, processing_type)

    raise ValueError("Satellite sensor '{}' is not implemented.".format(sensor))
