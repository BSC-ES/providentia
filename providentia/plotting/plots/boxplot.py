""" Data of the boxplot """
import numpy as np

from ...read_aux import drop_nans
from ...warnings_prv import show_message
from ..plot_aux import get_multispecies_conversion_factor, sizedist_bins


class BoxplotPlot:
    """Boxplot data; the matplotlib boxplot class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the BoxplotPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_data(self, networkspeci, data_labels, plot_options):
        """
        Gets the data of the boxplot: the networkspecies shown and, per networkspeci,
        the values of each box (NaNs dropped, normalised and converted to the
        multispecies units if asked). In the dashboard it also sets the multispecies
        option in plot_options (in place) and leaves out the data labels hidden in
        the legend. The drawing is done by make_boxplot in BoxplotMatplotlib.

        Parameters
        ----------
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies shown
            together (multispecies plots).
        data_labels : list
            Data arrays to plot.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        networkspecies : list
            Networkspecies shown, in order.
        boxes : dict
            Per networkspeci, the (data label, values) of each box in order; an empty
            list when none of its data labels has data.
        """

        # normalise networkspeci argument - it may be a single networkspeci (str)
        # or a list of networkspecies to show together (multispecies plots), e.g.
        # from a plot's checkable networkspecies combobox selection
        if isinstance(networkspeci, (list, tuple)):
            all_networkspecies = list(networkspeci)
            networkspeci = all_networkspecies[0]
        else:
            all_networkspecies = [networkspeci]

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # always make multispecies plot if there is more than one networkspeci and plot can be multispecies
        # remove first to make sure we don't use a previous appended multispecies
        if self.plotting.read_instance.mode == "dashboard":
            if 'multispecies' in plot_options:
                plot_options.remove('multispecies')
            if ((len(all_networkspecies) > 1)
                and ('multispecies' not in plot_options)):
                plot_options.append('multispecies')

            # in the dashboard, a data label hidden via the legend (a single
            # click) is left out of the boxplot altogether, rather than drawn
            # with its box hidden but its category tick and label left behind -
            # see Legend.toggle_visibility() in dashboard/components/legend.py,
            # which redraws the boxplot for exactly this rather than toggling
            # its elements' visibility in place like every other plot type
            active_labels = self.plotting.canvas_instance.plot_elements.get(
                "data_labels_active"
            )
            if active_labels is not None:
                data_labels = [
                    data_label
                    for data_label in data_labels
                    if data_label in active_labels
                ]

        # if multispecies in plot options then make plot for all networkspecies
        if "multispecies" in plot_options:
            networkspecies = all_networkspecies
            species = self.plotting.read_instance.species
        else:
            networkspecies = [networkspeci]
            species = [networkspeci.split("|")[1]]

        # determine if have all species are size distribution species
        if np.all([True if "vconcaerobin" in speci else False for speci in species]):
            sizedist = True
            radii_bins = np.array(
                [sizedist_bins[speci]["radius"] for speci in species]
            ).astype(np.float32)
            bin_widths = np.diff(np.log(radii_bins))
            bin_widths = np.append(bin_widths, bin_widths[-1])
        else:
            sizedist = False

        # if normalise in plot options, then get factor for normalisation (per observations and model)
        if "normalise" in plot_options:
            # initialise dict to store normalisation factors
            norm_factor = {}

            # iterate through data labels
            for data_label in data_labels:
                # initialse list to store bin means
                y_bins = []

                # iterate through networkspecies
                for ns in networkspecies:
                    # get valid data labels for networkspeci
                    valid_data_labels = (
                        self.plotting.canvas_instance.selected_station_data_labels[ns]
                    )

                    # if data label not in valid data labels, continue
                    if data_label not in valid_data_labels:
                        continue

                    # get data (flattened and drop NaNs)
                    data_array = drop_nans(
                        self.plotting.canvas_instance.selected_station_data[ns]["flat"][
                            valid_data_labels.index(data_label), 0, :
                        ]
                    )

                    # For area calculation, take mean over time for each bin
                    y_bins.append(np.nanmean(data_array))

                # create numpy array of bin means
                y_bins = np.array(y_bins)

                # calculate area under curve for normalisation
                if sizedist:
                    widths_used = bin_widths[: len(y_bins)]
                    area = np.sum(y_bins * widths_used)
                else:
                    area = np.nansum(y_bins)
                norm_factor[data_label] = area

        # iterate through networkspecies, getting the values of each box
        boxes = {}
        for ns in networkspecies:
            # get valid data labels for networkspeci
            valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[ns]

            # cut data_labels for those in valid data labels
            cut_data_labels = [
                data_label
                for data_label in data_labels
                if data_label in valid_data_labels
            ]

            boxes[ns] = []
            for data_label in cut_data_labels:
                # get data (flattened and drop NaNs)
                data_array = drop_nans(
                    self.plotting.canvas_instance.selected_station_data[ns]["flat"][
                        valid_data_labels.index(data_label), 0, :
                    ]
                )

                # normalise data array
                if "normalise" in plot_options:
                    data_array = data_array / norm_factor[data_label]

                # convert units
                if (
                    "multispecies" in plot_options
                    and self.plotting.read_instance.multispecies_units is not None
                ):
                    # get input and output units
                    speci = ns.split("|")[1]
                    conversion_factor = get_multispecies_conversion_factor(
                        self.plotting.read_instance, speci
                    )
                    if conversion_factor is not None:
                        msg = f"Converting units of {ns} for {data_label} to {self.plotting.read_instance.multispecies_units}."
                        show_message(self.plotting.read_instance, msg)
                        data_array *= conversion_factor

                boxes[ns].append((data_label, data_array))

        return networkspecies, boxes
