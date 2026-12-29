""" Non-GHOST surface observations for the Providentia interpolation. """

from surface import Surface


class NonGhost(Surface):
    """
    Surface observations of a non-GHOST network, with the station files in
    <nonghost_root>/<network>/<resolution>/<species>.
    """

    def __init__(self, network, resolution, nonghost_root):
        """
        Initiates the surface observations of one non-GHOST network.

        Parameters
        ----------
        network : str
            Network to handle, e.g. 'eea/eionet'.
        resolution : str
            Temporal resolution of the observations, e.g. 'hourly'.
        nonghost_root : str
            Root of the non-GHOST observational data.
        """

        super().__init__(f"{nonghost_root}/{network}/{resolution}")
