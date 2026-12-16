""" Drawing shared by the periodic plots (periodic statistic and periodic violin) with matplotlib """
from ....plots.periodic import PeriodicPlot


class PeriodicMatplotlib(PeriodicPlot):
    """Drawing shared by the periodic plots with matplotlib; PeriodicStatisticMatplotlib and
    PeriodicViolinMatplotlib inherit it"""

    def __init__(self, plotting):
        """
        Initialise the PeriodicMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axes the plot was last drawn on (one per temporal resolution) and its characteristics,
        # set by the drawing method, so that the methods called on that plot afterwards do not
        # need them passed
        self.ax = None
        self.plot_characteristics = None

    def get_periodic_axes(self):
        """
        Axes the periodic plot draws on: hides those of the temporal resolutions not relevant
        and shows those that are.

        Returns
        -------
        dict
            Axis of each relevant temporal resolution, in their order.
        """

        # hide non-relevant resolution axes
        for resolution in self.plotting.read_instance.periodic_nonrelevant_temporal_resolutions:
            self.ax[resolution].axis("off")
            self.ax[resolution].set_visible(False)

        # un-hide relevant resolution axes
        relevant_sub_axes = {}
        for resolution in self.plotting.read_instance.periodic_relevant_temporal_resolutions:
            self.ax[resolution].axis("on")
            self.ax[resolution].set_visible(True)
            relevant_sub_axes[resolution] = self.ax[resolution]

        return relevant_sub_axes
