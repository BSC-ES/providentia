""" Code shared by the periodic statistic and the periodic violin plots """
from ...dashboard.components.legend import Legend
from ..plot_aux import get_hex_code


class PeriodicPlot:
    """Code shared by the periodic statistic and the periodic violin (PeriodicStatisticPlot and
    PeriodicViolinPlot inherit it): the data labels to draw"""

    def __init__(self, plotting):
        """
        Initialise the PeriodicPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances, the distribution object and the
            plot element tracking.
        """

        self.plotting = plotting

    def get_data_labels(self, networkspeci, data_labels, plot_options):
        """
        Data labels a periodic plot draws.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        list
            The data labels asked for that have data for networkspeci (only the
            observations with the "obs" option).
        """

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        return cut_data_labels

    def get_hover_period_text(self, period, resolution):
        """
        A period as the hover box writes it: the hour as it is, the name of the day of the
        week or of the month otherwise.

        Parameters
        ----------
        period : int
            Period on the x axis (hour 0-23, day of the week 0-6, month 1-12).
        resolution : str
            Temporal resolution (hour, dayofweek, month).

        Returns
        -------
        str
            The period's text.
        """

        if resolution == "hour":
            return "{}".format(period)

        canvas_instance = self.plotting.canvas_instance
        period_names = [
            canvas_instance.temporal_axis_mapping_dict["long"][resolution][xtick]
            for xtick in canvas_instance.periodic_xticks[resolution]
        ]
        if resolution == "dayofweek":
            return period_names[period]
        # months start at 1
        return period_names[period - 1]

    def get_hover_content(self, data_labels, plot_characteristics, resolution):
        """
        What the hover box of a periodic plot says, the same for every engine: the temporal
        resolution hovered as its title, then one line per data label, with its display label
        in its colour. Each engine puts the values in and shows it.

        Parameters
        ----------
        data_labels : list
            Data labels shown in the box, in its order.
        plot_characteristics : dict
            Plot characteristics, with the decimals of the values (marker_annotate_rounding),
            which only the dashboard has, so 2 when they are not given.
        resolution : str
            Temporal resolution hovered (hour, dayofweek, month).

        Returns
        -------
        dict
            "title" (str), "lines" (list of dict with "label" and "colour", a hex code) and
            "rounding" (int).
        """

        read_instance = self.plotting.read_instance
        return {
            "title": {"hour": "Hour", "dayofweek": "Day", "month": "Month"}[resolution],
            "lines": [
                {
                    "label": Legend.get_display_label(read_instance, data_label),
                    "colour": get_hex_code(read_instance.plotting_params[data_label]["colour"]),
                }
                for data_label in data_labels
            ],
            "rounding": plot_characteristics.get("marker_annotate_rounding", 2),
        }
