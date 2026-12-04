""" Metadata plot drawn with matplotlib """
from ....plots.metadata import MetadataPlot
from ....plot_formatting import enable_cjk_font_fallback


class MetadataMatplotlib(MetadataPlot):
    """Metadata plot drawn with matplotlib, held by PlottingMatplotlib as self.metadata"""

    def __init__(self, plotting):
        """
        Initialise the MetadataMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_metadata(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Generates and renders a text-based summary of station metadata, including statistical aggregations of attributes.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : str
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the text to draw
        str_to_plot = self.get_data(networkspeci, self.plot_characteristics)

        # re-apply the CJK font fallback before drawing: plot_aux.py calls
        # sns.reset_orig() on every plot-parameters refresh, which restores
        # all rcParams and silently undoes the fallback
        enable_cjk_font_fallback()

        # plot string to axis
        plot_txt = self.ax.text(
            0.0,
            1.0,
            str_to_plot,
            transform=self.ax.transAxes,
            **self.plot_characteristics["plot"],
        )

        # modify limit to wrap text as axis width in pixels
        if self.plotting.read_instance.mode == "report":
            # get axis dimensions in pixels
            ax_width_px = (
                self.ax.bbox.width * self.plot_characteristics["figure"]["nrows"]
            )

        elif self.plotting.read_instance.mode == "library":
            # get axis dimensions in pixels
            ax_width_px = self.ax.bbox.width

        else:
            # get axis bounding box
            ax_bbox = self.ax.get_window_extent().transformed(
                self.plotting.canvas_instance.figure.dpi_scale_trans.inverted()
            )

            # get axis dimensions in inches
            ax_width_inches = ax_bbox.width

            # get axis dimensions in pixels
            ax_width_px = ax_width_inches * self.plotting.canvas_instance.figure.dpi

        # automatically sets limit as figure width
        plot_txt._get_wrap_line_width = lambda: ax_width_px

        # track plot elements
        if self.plotting.read_instance.mode not in ["report"]:
            self.plotting.track_plot_elements(
                self.plotting.read_instance.observations_data_label,
                "metadata",
                "plot",
                [plot_txt],
                bias=False,
            )
