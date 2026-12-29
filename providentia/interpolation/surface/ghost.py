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
