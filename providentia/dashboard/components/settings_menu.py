""" Class for plot settings menus """

from functools import partial
import platform

from PyQt5 import QtCore, QtGui, QtWidgets
import yaml

from providentia.auxiliar import CURRENT_PATH, join, correct_plot_type_name
from .checkable_combobox import CheckableComboBox
from .combobox import ComboBox
from .map_combobox import (
    MapColourmapCombobox,
    MapColourPresetCombobox,
    MapColourmapScaleCombobox,
    MapResolutionCombobox,
    MapProjectionCombobox,
    MapStyleCombobox,
)
from .menu_line_edit import MenuLineEdit
from .value_slider import ValueSlider
from ..formatting import set_formatting

PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
settings_dict = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings/internal/canvas_menus.yaml"))
)
# get operating system specific formatting
operating_system = platform.system()
if operating_system == "Darwin":
    formatting_dict = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_mac.yaml"))
    )
elif operating_system == "Linux":
    formatting_dict = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_linux.yaml"))
    )
elif operating_system in ["Windows", "MINGW32_NT", "MINGW64_NT"]:
    formatting_dict = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_windows.yaml"))
    )


class SettingsMenu(object):
    def __init__(self, plot_type, canvas_instance, read_instance):
        """
        Initialise object to create plot settings menu

        Parameters
        ----------
        plot_type : str
            Plot type
        canvas_instance : instance
            Canvas instance
        """

        self.canvas_instance = canvas_instance
        self.read_instance = read_instance

        self.elements = list(settings_dict[plot_type].keys())
        self.buttons = {}
        self.labels = {}
        self.comboboxes = {}
        self.checkable_comboboxes = {}
        self.sliders = {}
        self.checkboxes = {}
        self.plot_type = plot_type
        self.lineedits = {}
        # a plot type can define more than one container (e.g. a nested
        # sub-menu's own background panel, positioned separately from the
        # main one) - self.container keeps pointing at the last one built,
        # for the common single-container case
        self.containers = {}

        # create the menu's elements in the order of canvas_menus.yaml
        self.add_elements()

        # the menu's sliders are fitted together, so they all end at the same
        # point - see ValueSlider.fit_group()
        sliders = list(self.sliders.values())
        for slider in sliders:
            slider.group = sliders
        if sliders:
            sliders[0].fit_group()

        # keep the menu and what every menu has on the canvas as
        # "<plot_type>_menu", "<plot_type>_elements", "<plot_type>_options"
        # (not in every menu) and "<plot_type>_networkspecies", the names the
        # rest of the canvas uses
        setattr(self.canvas_instance, f"{self.plot_type}_menu", self)
        setattr(self.canvas_instance, f"{self.plot_type}_elements", self.get_elements())
        if "options" in self.checkable_comboboxes:
            setattr(
                self.canvas_instance,
                f"{self.plot_type}_options",
                self.checkable_comboboxes["options"],
            )
        # a checkable combobox in the plots that show several networks or
        # species at once (statsummary, boxplot, heatmap, table)
        if "networkspecies" in self.comboboxes:
            networkspecies = self.comboboxes["networkspecies"]
        else:
            networkspecies = self.checkable_comboboxes["networkspecies"]
        setattr(self.canvas_instance, f"{self.plot_type}_networkspecies", networkspecies)

    def add_elements(self):
        """
        Create the menu's elements in the order of canvas_menus.yaml, place
        them relative to the settings button, hide them and keep each in the
        dictionary of its type
        """

        for element_name in self.elements:
            element_settings = settings_dict[self.plot_type][element_name]
            element_type = element_settings["element_type"]
            if element_type in [
                "button",
                "container",
                "label",
                "combobox",
                "checkable_combobox",
                "slider",
                "checkbox",
                "lineedit",
            ]:
                # Add element
                element = getattr(self, "add_" + element_type)(element_settings)

                # Add options as items to options combobox
                if element_name == "options":
                    corrected_plot_type = correct_plot_type_name(self.plot_type)
                    element.addItems(
                        self.canvas_instance.plot_characteristics[
                            corrected_plot_type
                        ]["plot_options"]
                    )

                # Apply common properties
                if "relative_position" in element_settings.keys():
                    element.move(
                        self.buttons["settings_button"].x()
                        + element_settings["relative_position"][0],
                        self.buttons["settings_button"].y()
                        + element_settings["relative_position"][1],
                    )
                if "size" in element_settings.keys():
                    element.resize(
                        element_settings["size"][0], element_settings["size"][1]
                    )
                    # a slider shares its width with the value shown beside it -
                    # see the fitting once every element has been added, below
                    if element_type == "slider":
                        element.footprint_width = element_settings["size"][0]
                if "fixed_width" in element_settings.keys():
                    element.setFixedWidth(element_settings["fixed_width"])
                if "style" in element_settings.keys():
                    element.setStyleSheet(element_settings["style"])
                if "object_name" in element_settings.keys():
                    element.setObjectName(element_settings["object_name"])

                # Hide element
                element.hide()

                # Save element in corresponding dictionary
                if element_type == "container":
                    self.container = element
                    self.containers[element_name] = element
                elif element_type in ["button", "label", "slider", "lineedit"]:
                    getattr(self, element_type + "s")[element_name] = element
                elif element_type in ["combobox", "checkable_combobox", "checkbox"]:
                    getattr(self, element_type + "es")[element_name] = element

            else:
                error = f"Error: Unknown element type: {element_type}"
                self.read_instance.logger.error(error)

        return None

    def add_button(self, element_settings):
        """
        Add button as settings menu

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QPushButton
            Button
        """

        button = set_formatting(
            QtWidgets.QPushButton(self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        # icon-only (the plot corner gear/save buttons) or text-only (e.g.
        # a nested sub-menu's nav button) - support either
        if "path" in element_settings.keys():
            button.setIcon(QtGui.QIcon(join(CURRENT_PATH, element_settings["path"])))
            button.setIconSize(
                QtCore.QSize(element_settings["size"][0], element_settings["size"][1])
            )
        if "text" in element_settings.keys():
            button.setText(element_settings["text"])
        button.clicked.connect(partial(self.connect, element_settings["function"]))

        # deliberately not click-focusable - taking focus on click makes a
        # field being edited commit during the press, so the redraw that
        # triggers runs before the release and the click never completes.
        # SettingsMenu.connect() applies any pending edit anyway
        button.setFocusPolicy(QtCore.Qt.NoFocus)

        return button

    def add_container(self, element_settings):
        """
        Add elements container

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QWidget
            Container
        """

        container = set_formatting(
            QtWidgets.QWidget(self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        # clicking the panel background takes focus, so a line edit being
        # edited inside it commits. Without this the background is
        # focus-transparent and clicking off a field changed nothing
        container.setFocusPolicy(QtCore.Qt.ClickFocus)
        container.raise_()

        return container

    def add_label(self, element_settings):
        """
        Add label

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QLabel
            Label
        """

        if "formatting_dict" in element_settings.keys():
            label = set_formatting(
                QtWidgets.QLabel(element_settings["text"], self.canvas_instance),
                formatting_dict[element_settings["formatting_dict"]],
            )
        else:
            label = QtWidgets.QLabel(element_settings["text"], self.canvas_instance)

        return label

    def add_combobox(self, element_settings):
        """
        Add combobox

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QComboBox
            Combobox
        """

        # a combobox whose items are shown with an icon names its class in
        # canvas_menus.yaml (e.g. the map's colourmap and projection)
        combobox_classes = {
            "MapColourmapCombobox": MapColourmapCombobox,
            "MapProjectionCombobox": MapProjectionCombobox,
            "MapStyleCombobox": MapStyleCombobox,
            "MapColourPresetCombobox": MapColourPresetCombobox,
            "MapResolutionCombobox": MapResolutionCombobox,
            "MapColourmapScaleCombobox": MapColourmapScaleCombobox,
        }
        if "combobox_class" in element_settings:
            combobox_class = combobox_classes[element_settings["combobox_class"]]
        else:
            combobox_class = ComboBox

        combobox = set_formatting(
            combobox_class(self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        combobox.currentTextChanged.connect(
            partial(self.connect, element_settings["function"])
        )

        return combobox

    def add_slider(self, element_settings):
        """
        Add slider

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        ValueSlider
            Slider
        """

        slider = ValueSlider(
            self.canvas_instance,
            value_divisor=element_settings.get("value_divisor", 1),
            unit=element_settings.get("value_unit"),
            get_timestep=self.get_smoothing_timestep,
        )
        slider.setTracking(element_settings["tracking"])
        slider.setTickInterval(element_settings["tick_interval"])
        if "minimum" in element_settings.keys():
            slider.setMinimum(int(element_settings["minimum"]))
        if "maximum" in element_settings.keys():
            slider.setMaximum(int(element_settings["maximum"]))
        if "value" in element_settings.keys():
            slider.setValue(int(element_settings["value"]))
        
        # the maximum and the value can come from plot_characteristics, scaled
        # to the slider's integer positions (e.g. a line width of 1.5 at 15
        # with a factor of 10)
        if "plot_characteristics" in element_settings.keys():
            plot_characteristics = self.canvas_instance.plot_characteristics
            for key in element_settings["plot_characteristics"]:
                plot_characteristics = plot_characteristics[key]
            if "maximum_factor" in element_settings.keys():
                slider.setMaximum(int(plot_characteristics * element_settings["maximum_factor"]))
            if "value_factor" in element_settings.keys():
                slider.setValue(int(plot_characteristics * element_settings["value_factor"]))
        
        slider.valueChanged.connect(partial(self.connect, element_settings["function"]))

        return slider

    def get_smoothing_timestep(self):
        """
        Get the temporal resolution of the points the timeseries smoothing
        window counts: the chunks when the timeseries is chunked, otherwise
        the data's own (see plot_options.smooth()).

        Returns
        -------
        str or None
            Temporal resolution, or None if it cannot be told yet
        """

        chunk_stat = getattr(self.canvas_instance, "timeseries_chunk_stat", None)
        chunk_resolution = getattr(
            self.canvas_instance, "timeseries_chunk_resolution", None
        )
        if (chunk_stat is not None) and (chunk_resolution is not None):
            chunk_texts = [chunk_stat.currentText(), chunk_resolution.currentText()]
            if not any(text in ["", "None"] for text in chunk_texts):
                return chunk_resolution.currentText()

        return getattr(self.canvas_instance.read_instance, "active_resolution", None)

    def add_checkable_combobox(self, element_settings):
        """
        Add checkable combobox

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QComboBox
            Combobox with options to check
        """

        checkable_combobox = set_formatting(
            CheckableComboBox(self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        checkable_combobox.checkedItemsChanged.connect(
            partial(self.connect, element_settings["function"])
        )

        return checkable_combobox

    def add_checkbox(self, element_settings):
        """
        Add checkbox

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QCheckbox
            Combobox
        """

        combobox = set_formatting(
            QtWidgets.QCheckBox(element_settings["text"], self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        combobox.stateChanged.connect(
            partial(self.connect, element_settings["function"])
        )

        # deliberately not click-focusable - taking focus on click makes a
        # field being edited commit during the press, so the redraw that
        # triggers runs before the release and the click never completes.
        # SettingsMenu.connect() applies any pending edit anyway
        combobox.setFocusPolicy(QtCore.Qt.NoFocus)

        return combobox

    def add_lineedit(self, element_settings):
        """
        Add line edit

        Parameters
        ----------
        element_settings : dict
            Settings

        Returns
        -------
        QtWidgets.QLineEdit
            Line edit
        """

        lineedit = set_formatting(
            MenuLineEdit(self.canvas_instance),
            formatting_dict[element_settings["formatting_dict"]],
        )
        if "placeholder" in element_settings.keys():
            lineedit.setPlaceholderText(element_settings["placeholder"])
        # committed (Enter, or clicking away), not textChanged - typing
        # shouldn't redraw the map on every keystroke. MenuLineEdit's own
        # signal rather than editingFinished, which Qt suppresses on
        # focus-out when a validator considers the text intermediate
        lineedit.committed.connect(
            partial(self.connect, element_settings["function"])
        )

        return lineedit

    def get_elements(self):
        """
        Get elements inside menu settings

        Returns
        -------
        list
            Menu settings elements
        """

        return [
            *self.containers.values(),
            *self.sliders.values(),
            *self.comboboxes.values(),
            *self.labels.values(),
            *self.checkable_comboboxes.values(),
            *self.checkboxes.values(),
            *self.lineedits.values(),
        ]

    def get_interactive_elements(self):
        """
        Get the menu's entry of the canvas's interactive_elements: the menu
        starts hidden, and each slider or checkbox with an "interactive_key"
        in canvas_menus.yaml is listed under that key, in the order of the
        YAML (the handlers pick some by position, e.g. the map's unselected
        and selected marker sliders)

        Returns
        -------
        dict
            "hidden" and the lists of elements under their interactive keys
        """

        elements = {**self.sliders, **self.checkboxes}
        interactive_elements = {"hidden": True}
        for element_name, element_settings in settings_dict[self.plot_type].items():
            if "interactive_key" not in element_settings:
                continue
            interactive_key = element_settings["interactive_key"]
            # the first element of a key starts its list, the next ones are
            # added to it (e.g. the map's two "markersize_sl" sliders)
            if interactive_key not in interactive_elements:
                interactive_elements[interactive_key] = []
            interactive_elements[interactive_key].append(elements[element_name])

        return interactive_elements

    def connect(self, function):
        """
        Connect element to functions in settings dictionary

        Parameters
        ----------
        function : str
            Function name
        """

        if hasattr(self.canvas_instance, "interactive_elements"):
            # Call function only after all elements have been added
            if self.canvas_instance.interactive_elements.keys() == settings_dict.keys():
                # apply any field holding an uncommitted value before this
                # control's handler runs, so a value typed and then abandoned
                # is never dropped. The commit calls each field's handler
                # directly, so this cannot re-enter here
                commit = getattr(
                    self.canvas_instance, "commit_map_pending_edits", None
                )
                if commit is not None:
                    commit()

                # some plots share the same function (heatmap, periodic) 
                # but we need to pass the plot type
                if function == "handle_statistic_update":
                    getattr(self.canvas_instance, function)(self.plot_type)
                else:
                    getattr(self.canvas_instance, function)()

        return None
