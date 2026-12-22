""" Satellite observation sensors for the Providentia interpolation. """

import os

import yaml

# get current path and providentia root path
CURRENT_PATH = os.path.abspath(os.path.dirname(__file__))
PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-2])


# load the defined satellite sensors settings
satellite_sensors_settings = yaml.safe_load(
    open(os.path.join(PROVIDENTIA_ROOT, "settings", "satellites.yaml"))
)


class Satellites:
    """
    Parent class for satellite observation sensors.

    Reads the sensor settings (paths, species root map) from
    settings/satellites.yaml and defines the interface that every satellite
    sensor child class has to implement. The directory and file structure
    conventions of the orbit files are specific to each sensor and are
    therefore implemented by the sensor child classes (e.g. tropomi.py).
    """

    def __init__(self, sensor, species):
        """
        Initiates a satellite observation sensor for one species.

        Parameters
        ----------
        sensor : str
            Satellite sensor to handle, e.g. 'tropomi'. Must be a top-level
            key of settings/satellites.yaml.
        species : str
            Providentia species to process, e.g. 'sconcno2'. Must be a key
            of the sensor's species root map.
        """
        self.sensor = sensor
        self.species = species

        if sensor not in satellite_sensors_settings:
            raise ValueError(
                "Satellite sensor '{}' is not defined in settings/satellites.yaml.".format(
                    sensor
                )
            )

        # subpath of the sensor below the satellite observation root
        self.path = satellite_sensors_settings[sensor]["path"]

        # satellite product directory of the species
        species_root_map = satellite_sensors_settings[sensor].get(
            "species_root_map", {}
        )
        if species not in species_root_map:
            raise ValueError(
                "Species '{}' has no satellite product directory defined for satellite sensor '{}'.".format(
                    species, sensor
                )
            )
        self.species_root = species_root_map[species]

    def get_sat_obs_root(self, nonghost_root, processing_level, processing_type="OFFL"):
        """
        Root directory of the sensor' orbit files below a non-GHOST root.

        To be implemented by the sensors child classes.

        Parameters
        ----------
        nonghost_root : str
            Root of the non-GHOST observational data.
        processing_level : str
            Processing level of the satellite observations, e.g. L2.
        processing_type : str
            Processing type of the satellite observations, e.g. OFFL.
            
        Returns
        -------
        sat_obs_root : str
            Root directory of the sensors orbit files.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'get_sat_obs_root'."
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

    def find_obs_files(self, sat_obs_root):
        """
        Find all satellite orbit files of the sensors species below a
        satellite observation root.

        To be implemented by the sensors child classes.

        Parameters
        ----------
        sat_obs_root : str
            Root directory of the satellite orbit files.

        Returns
        -------
        orbit file paths : list of str
            Paths of the orbit files.
        """
        raise NotImplementedError(
            "The satellite sensor child class must implement 'find_obs_files'."
        )


def get_satellite(sensor, species):
    """
    Get the satellite observation handler of one satellite sensor and species.

    Parameters
    ----------
    sensor : str
        Satellite sensor to handle, e.g. 'tropomi'.
    species : str
        Providentia species to process, e.g. 'sconcno2'.

    Returns
    -------
    handler : Satellites
        Handler (child class instance) of the satellite sensor.
    """
    if sensor == "tropomi":
        from tropomi import Tropomi

        return Tropomi(sensor, species)

    raise ValueError("Satellite sensor '{}' is not implemented.".format(sensor))
