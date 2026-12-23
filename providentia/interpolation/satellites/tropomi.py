""" TROPOMI satellite observations for the Providentia interpolation. """

import glob
import os
import re

from satellites import Satellites


class Tropomi(Satellites):
    """
    TROPOMI/S5P satellite observations.

    Implements the TROPOMI orbit files conventions: the orbits are found with
    the path of settings/satellites.yaml below <nonghost_root>/satellite
    (s5p/tropomi/<processing level>/<species product directory>/<processing type>/<version>/)
    and follow the S5P file naming convention,
    e.g. S5P_OFFL_L2__NO2____20241230T090129_20241230T104259_37384_03_020800_20250101T182752.nc
    """

    def find_obs_files(self):
        """
        Find all TROPOMI orbit files of the sensor species matching the search
        pattern of the orbit files (obs_files_pattern, e.g.
        <nonghost_root>/satellite/s5p/tropomi/L2/NO2/OFFL/v*/*.nc), keeping only
        the newest version of each orbit. Files whose name do not follow the
        TROPOMI naming convention, or that belong to another species, are ignored.

        Returns
        -------
        orbit file paths : list of str
            Paths of the orbits files, in chronological order of the orbits.
        """
        # get all orbits files available under any version of the sensor
        all_files = sorted(glob.glob(self.obs_files_pattern))

        # parse files names and keep the highest version of each orbit of the species
        newest_orbits = {}
        for file_path in all_files:
            parsed = self.parse_filename(file_path)
            if parsed is None:
                continue
            if parsed["species"].upper() != self.satellite_species.upper():
                continue
            orbit = (parsed["processing_class"], parsed["orbit"], parsed["chunk"])
            if orbit not in newest_orbits or int(parsed["version"]) > int(
                newest_orbits[orbit]["version"]
            ):
                parsed["file_path"] = file_path
                newest_orbits[orbit] = parsed

        return sorted(orbit["file_path"] for orbit in newest_orbits.values())

    def parse_filename(self, filename):
        """
        Parse the files name of a TROPOMI orbits file into its components.

        Parameters
        ----------
        filename : str
            Basename (or full path) of a TROPOMI orbit file, e.g.
            "S5P_OFFL_L2__NO2____20241230T090129_20241230T104259_37384_03_020800_20250101T182752.nc"

        Returns
        -------
        dict or None
            Dictionary with the files name components (platform, processing_class, level,
            species, start_datetime, end_datetime, orbit, chunk, version, creation_datetime),
            or None if the files name does not follow the TROPOMI naming convention.
        """

        # TROPOMI orbits files follow the S5P naming convention, e.g.
        # S5P_OFFL_L2__NO2____20241230T090129_20241230T104259_37384_03_020800_20250101T182752.nc
        # (platform, processing class, level, species, orbit start/end datetimes, orbit,
        # chunk, processor version, creation datetime)
        satellite_filename_pattern = re.compile(
            r"^(?P<platform>[A-Za-z0-9]+)_(?P<processing_class>[A-Za-z]+)_L(?P<level>\d+)__"
            r"(?P<species>[A-Za-z0-9_]+?)_+(?P<start_datetime>\d{8}T\d{6})_"
            r"(?P<end_datetime>\d{8}T\d{6})_(?P<orbit>\d+)_(?P<chunk>\d+)_(?P<version>\d+)_"
            r"(?P<creation_datetime>\d{8}T\d{6})\.nc$"
        )

        match = satellite_filename_pattern.match(os.path.basename(filename))

        if match is None:
            return None

        return match.groupdict()
