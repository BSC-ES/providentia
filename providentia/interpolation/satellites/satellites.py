""" Satellite observation sensors for the Providentia interpolation. """

import os

import yaml

from providentia.interpolation.interpolation import Interpolation

# get current path and providentia root path
CURRENT_PATH = os.path.abspath(os.path.dirname(__file__))
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-3])


# load the defined satellite sensors settings
satellite_sensors_settings = yaml.safe_load(
    open(os.path.join(PROVIDENTIA_ROOT, "settings", "satellites.yaml"))
)


class Satellites(Interpolation):
    """
    Parent class for satellite observation sensors.

    Reads the sensor settings (path, species mapping) from
    settings/satellites.yaml, builds the search pattern of the orbit files
    from the path, and defines the interface that every satellite sensor
    child class has to implement. The file naming conventions of the orbit
    files are specific to each sensor and are therefore implemented by the
    sensor child classes (e.g. tropomi.py).

    The submission only uses it to find the orbit files, without a task. An
    interpolation task runs set_up_task and the steps of Interpolation too, and
    stops at get_observational_objects, as the interpolation described in
    https://github.com/BSC-ES/providentia/issues/1011 is not implemented yet.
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

        super().__init__()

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

    def get_observational_objects(self):
        """Read the orbits of the satellite to interpolate to."""

        raise NotImplementedError(
            f"Interpolation against {self.sensor} is not implemented yet."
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
