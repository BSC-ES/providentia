""" Surface observations (stations) for the Providentia interpolation. """

import glob

from interp_aux import check_for_ghost


class Surface:
    """
    Parent class for surface observations.

    Finds the station files of a network, which have the same names in every
    network (<species>_<yearmonth>*.nc). The folder of the files is different
    for GHOST and non-GHOST networks and is therefore set by the child classes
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
