from matplotlib.colors import to_hex
import plotly.graph_objects as go

from .plot_options import add_bias_line, format_plot_options
from ...plotting import Plotting
from .plots.timeseries import TimeseriesPlotly
from .plots.map import MapPlotly



class PlottingPlotly(Plotting):
    """Class for plotting with plotly: Plotly Dash (web-based) and library"""

    def __init__(self, read_instance=None, canvas_instance=None):
        """
        Initialise the PlottingPlotly instance.

        Parameters
        ----------
        read_instance : object, optional
            The data management instance containing configuration and raw data.
        canvas_instance : object, optional
            The instance that holds the plot characteristics and the selected data.
        """

        super(PlottingPlotly, self).__init__(
            read_instance=read_instance, canvas_instance=canvas_instance
        )

        # each plot moved to plots/ is drawn by its own object, reached through make_<plot> below
        self.timeseries = TimeseriesPlotly(self)
        self.map = MapPlotly(self)

    def create_figure(
        self, plot_type, base_plot_type, networkspeci, width=None, height=None, legend=True
    ):
        """
        Creates the plotly figure of a library plot, which has no axes to pass around.

        Parameters
        ----------
        plot_type : str
            Plot type, with its options, whose figsize is the size of a figure not given one
            (plotly figures are otherwise all created the same).
        base_plot_type : str
            Plot type without options (not used).
        networkspeci : str
            Current networkspeci (not used).
        width : float, optional
            Width in pixels of where the figure is shown, which only sizes the stations of the
            map, by default the first value of the plot's figsize in the plotly block of
            plot_characteristics.yaml (the figure takes the size of where it is shown).
        height : float, optional
            Height in pixels of where the figure is shown, which only sizes the stations of the
            map, by default the second value of the plot's figsize in the plotly block of
            plot_characteristics.yaml.
        legend : bool, optional
            Indicates if the legend is shown, by default True.

        Returns
        -------
        fig : plotly.graph_objects.Figure
            Figure.
        relevant_ax : None
            Plotly figures have no axes.
        main_gs : None
            Plotly figures have no grid for the legend, which plotly draws itself.
        """

        # plotly draws its own legend from the trace names, unless told not to
        fig = go.Figure(layout={"showlegend": legend})

        # size in pixels of where the figure is shown, which sizes the stations of the map; a
        # size not given is the plot's figsize in plot_characteristics.yaml
        default_width, default_height = self.canvas_instance.plot_characteristics[plot_type]["figsize"]
        self.figure_size = (
            width if width is not None else default_width,
            height if height is not None else default_height,
        )

        return fig, None, None

    def format_figure(
        self,
        fig,
        relevant_ax,
        main_gs,
        plot_type,
        base_plot_type,
        networkspeci,
        plot_options,
        title=None,
        xlabel=None,
        ylabel=None,
        relevant_data_labels=None,
        legend_data_labels=None,
        legend=True,
        set_obs_legend=True,
        cb=True,
        zstat=None,
        speci=None,
        labela="",
        map_extent=None,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Sets the title and the axis titles of a library plot, and applies its plot options
        (see engines/plotly/plot_options.py). The other arguments are those that the matplotlib class
        needs to format its axes and add its legend and colourbar, which plotly figures do not
        have or draw themselves.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure of the plot.
        relevant_ax : object
            Axis of the plot (not used, None for plotly).
        main_gs : matplotlib.gridspec.GridSpec
            Grid of the figure, whose second row is for the legend (not used, None for plotly).
        plot_type : str
            Plot type, with its options (e.g. timeseries_bias).
        base_plot_type : str
            Plot type without options (e.g. timeseries).
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_options : list
            Options to configure plot.
        title : str, optional
            Title of the plot.
        xlabel : str, optional
            Label of the x axis.
        ylabel : str, optional
            Label of the y axis.
        relevant_data_labels : list, optional
            Data labels plotted.
        legend_data_labels : list, optional
            Data labels to show in the legend.
        legend : bool, optional
            Indicates if legend appears on plot.
        set_obs_legend : bool, optional
            Indicates if observations appear on legend.
        cb : bool, optional
            Indicates if colourbar appears on plot.
        zstat : str, optional
            Statistic of the plot.
        speci : str, optional
            Current species.
        labela : str, optional
            Label of first dataset.
        map_extent : list, optional
            Extent of the map.
        chunk_stat : str, optional
            Chunk statistic.
        chunk_resolution : str, optional
            Chunk resolution.
        """

        plot_characteristics = self.canvas_instance.plot_characteristics[plot_type]

        # plotly figures have no matplotlib axes, so the title is set on the figure layout
        if title:
            fig.update_layout(
                title_text=title.replace("\n", "<br>"),
                title_font_size=plot_characteristics["axis_title"]["fontsize"],
                title_x=0.5,
                title_xanchor="center",
                title_xref="paper",
            )

        # axis titles
        if xlabel:
            fig.update_xaxes(
                title_text=xlabel,
                title_font_size=plot_characteristics["xlabel"]["fontsize"],
            )
        if ylabel:
            fig.update_yaxes(
                title_text=ylabel,
                title_font_size=plot_characteristics["ylabel"]["fontsize"],
            )

        # apply the plot options (log axes, ...)
        format_plot_options(fig, plot_options)

    def make_timeseries(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Draws the timeseries, see TimeseriesPlotly.make_timeseries.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        chunk_stat : str, optional
            Chunk statistic.
        chunk_resolution : str, optional
            Chunk resolution.
        """

        return self.timeseries.make_timeseries(
            fig,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

    def make_map(
        self,
        fig,
        networkspeci,
        plot_characteristics,
        plot_options,
        zstat=None,
        labela="",
        labelb="",
        var=None,
        lat=None,
        lon=None,
        date_range=None,
        map_extent=None,
    ):
        """
        Draws the map, see MapPlotly.make_map.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot (not used yet in plotly).
        zstat : str, optional
            Statistic to plot.
        labela : str, optional
            Label of first dataset.
        labelb : str, optional
            Label of second dataset (if defined then a bias plot is made).
        var : np.ndarray, optional
            Gridded model data, by default None (no grid).
        lat : np.ndarray, optional
            Latitudes of the gridded model data, by default None (no grid).
        lon : np.ndarray, optional
            Longitudes of the gridded model data, by default None (no grid).
        date_range : tuple, optional
            Start and end (inclusive) datetimes of period used for station statistics,
            by default None (all loaded period).
        map_extent : array-like, shape (4,), optional
            Extent of the map (not used yet in plotly, which shows all the data).
        """

        return self.map.make_map(
            fig,
            networkspeci,
            plot_characteristics,
            plot_options,
            zstat=zstat,
            labela=labela,
            labelb=labelb,
            var=var,
            lat=lat,
            lon=lon,
            date_range=date_range,
            map_extent=map_extent,
        )

    def make_distribution(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        data_range_min=None,
        data_range_max=None,
        zstat=None,
        station_statistic_range=None,
    ):
        """
        Renders the probability density functions of get_distribution_data as plotly lines.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        data_range_min : float, optional
            Minimum data range of distribution plot grid.
        data_range_max : float, optional
            Maximum data range of distribution plot grid.
        zstat : str, optional
            Statistic parsed from a "distribution-<stat>" plot type, see get_distribution_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see get_distribution_data.
        """

        # get PDF per data label (None if the plot is not made)
        distribution_data = self.get_distribution_data(
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )
        if distribution_data is None:
            return
        x_grid, PDFs_sampled, bias = distribution_data

        # keep only the room that the tick labels and the titles need (see make_timeseries)
        fig.update_layout(margin=plot_characteristics["margin"])

        # plot horizontal line across x axis at 0 if bias plot
        if bias:
            add_bias_line(
                fig, plot_characteristics["bias_line"], plot_characteristics["bias_line"]["y"]
            )

        # iterate through data labels, with every point of the PDF as in matplotlib
        for data_label, PDF_sampled in PDFs_sampled.items():
            fig.add_trace(
                go.Scatter(
                    x=x_grid,
                    y=PDF_sampled,
                    mode="lines",
                    name=data_label,
                    # model colours are RGB tuples (0-1), which plotly does not accept
                    line_color=to_hex(self.read_instance.plotting_params[data_label]["colour"]),
                    line_width=plot_characteristics["plot"]["linewidth"],
                )
            )

    def make_table(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstats=None,
        statsummary=False,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Renders a table of statistical metrics as a plotly table, with the
        cells or column labels coloured as the data labels.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstats : list, optional
            Statistics.
        statsummary : boolean, optional
            To indicate if making alternative statistical summary table plot.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.
        """

        (
            stats_df,
            col_labels,
            networkspecies,
            subsections,
            cell_colours,
            col_colours,
            bias,
        ) = self.get_table_data(
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats=zstats,
            statsummary=statsummary,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

        # plotly tables are filled column by column, and show values as matplotlib does
        # when written as text
        columns = [[str(value) for value in stats_df[column]] for column in stats_df.columns]

        # plotly cannot merge cells: in the networkspecies and subsections columns (if any),
        # a value repeated in the rows below is left blank instead
        for column, rows in zip(
            ["networkspecies", "subsections"], (networkspecies, subsections)
        ):
            if column in stats_df.columns:
                column_ii = list(stats_df.columns).index(column)
                columns[column_ii] = [
                    "" if (row_ii > 0) and (row == rows[row_ii - 1]) else value
                    for row_ii, (row, value) in enumerate(zip(rows, columns[column_ii]))
                ]

        # model colours are RGB tuples (0-1), which plotly does not accept
        if cell_colours is not None:
            cells_fill = [
                [to_hex(colour) for colour in column] for column in cell_colours.T
            ]
        else:
            cells_fill = "white"
        if col_colours is not None:
            header_fill = [to_hex(colour) for colour in col_colours]
        else:
            header_fill = "white"

        # plotly leaves 80px on the left, right and bottom and 100px on top by default: only the
        # room that the title needs is kept, so that the table takes more of the figure
        fig.update_layout(margin=plot_characteristics["margin"])

        # plotly sets column widths as shares of the table, which it stretches across the
        # figure: the columns with labels (networkspecies, subsections, data labels), the ones
        # without a header, take the share of their longest text and a little padding, and the
        # columns of statistics all take the same share, that of the longest of them, so the
        # labels take no more room than they need
        text_lengths = [
            max(len(str(text)) for text in [label, *column])
            for label, column in zip(col_labels, columns)
        ]
        stats_width = max(
            (length for length, label in zip(text_lengths, col_labels) if label), default=0
        )
        column_widths = [
            stats_width if label else length + plot_characteristics["label_padding"]
            for length, label in zip(text_lengths, col_labels)
        ]

        fig.add_trace(
            go.Table(
                columnwidth=column_widths,
                header=dict(
                    values=col_labels,
                    fill_color=header_fill,
                    line_color="black",
                    font_size=plot_characteristics["fontsize"],
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=plot_characteristics["row_height"],
                ),
                cells=dict(
                    values=columns,
                    fill_color=cells_fill,
                    line_color="black",
                    font_size=plot_characteristics["fontsize"],
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=plot_characteristics["row_height"],
                ),
            )
        )
