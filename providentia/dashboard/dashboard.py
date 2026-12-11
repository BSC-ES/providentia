""" Class for Providentia dashboard mode """

from collections import OrderedDict
import copy
from functools import partial
import logging
import os
import sys
import time
from weakref import WeakKeyDictionary

import matplotlib
from matplotlib.projections import PolarAxes
import mpl_toolkits.axisartist.floating_axes as fa
import numpy as np
from packaging.version import Version
from PyQt5 import QtCore, QtWidgets, QtGui
import yaml

from providentia.auxiliar import CURRENT_PATH, join, expand_plot_characteristics, correct_plot_type_name
from .canvas import Canvas
from ..configuration import load_conf
from ..configuration import ProvConfiguration
from ..plotting.plot_options import update_plot_options
from .components.checkable_combobox import CheckableComboBox
from .components.combobox import ComboBox
from .components.date_line_edit import DateLineEdit
from .components.date_time_picker import DateTimePicker
from .components.vline import QVLine
from .components.input_dialog import InputDialog
from .components.menu_edit_commit_filter import MenuEditCommitFilter
from .components.multi_switch import MultiSwitch
from .components.cursor import Cursor
from .formatting import set_formatting
from .fields_menus import (
    init_models,
    init_flags,
    init_qa,
    update_qa,
    update_flags,
    init_metadata,
    init_multispecies,
    init_period,
    init_coverage,
    multispecies_conf,
    update_coverage_fields,
    update_period_fields,
    update_metadata_fields,
)
from ..plotting.engines.matplotlib.plot_formatting import format_axis
from .components.pop_up_window import PopUpWindow
from ..read import DataReader
from ..read_aux import (
    check_for_ghost,
    get_default_qa,
    generate_file_trees,
    get_model_id,
    get_networks_with_data,
    get_resolutions_with_data,
    get_valid_models,
    get_valid_obs_files_in_date_range,
)
from .components.toolbar import NavigationToolbar
from ..warnings_prv import show_message

# set font DPI for uniform dashboard appearance across systems
os.environ["QT_FONT_DPI"] = "96"
# enable high DPI pixmaps
QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)

PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])


# plots showing a table or a written summary rather than a range of data.
# There is nothing in them to zoom into, and the toolbar's rubber band only
# left them redrawn at a scale that made them unreadable
NON_NAVIGABLE_PLOTS = [
    "contingencytable",
    "fairmode-statsummary",
    "metadata",
    "statsummary",
]


def disable_axis_navigation(axes):
    """
    Stop the navigation toolbar zooming or panning the given axes, through
    the hooks its rubber band checks before acting.

    Parameters
    ----------
    axes : object
        An axis, a list of axes, or a dict of them
    """

    if isinstance(axes, dict):
        axes = list(axes.values())
    elif not isinstance(axes, (list, tuple)):
        axes = [axes]

    for ax in axes:
        ax.can_zoom = lambda: False
        ax.can_pan = lambda: False

    return None


class Dashboard(QtWidgets.QWidget):
    """Class that generates Providentia dashboard interface."""

    # create signals that are fired upon resizing/moving of main Providentia window
    resized = QtCore.pyqtSignal()
    move = QtCore.pyqtSignal()

    def __init__(self, **kwargs):
        """
        Initialise the Dashboard instance.

        Parameters
        ----------
        **kwargs : dict
            Arbitrary keyword arguments used to configure the dashboard
            settings and override default configuration values.
        """

        # allow access to methods of parent class QtWidgets.QWidget
        super(Dashboard, self).__init__()

        # update self with command line arguments
        self.commandline_arguments = copy.deepcopy(kwargs)
        self.commandline_arguments["dashboard"] = True

        # load statistical yamls
        self.basic_stats = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/basic_stats.yaml"))
        )
        self.modbias_stats = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/model_bias_stats.yaml"))
        )

        # load coverage information
        self.coverage_info = yaml.safe_load(
            open(join(PROVIDENTIA_ROOT, "settings/internal/coverage.yaml"))
        )

        # save warnings that appear next in to show them after the UI is initialised
        self.delay = True
        self.delayed_warnings = []

        # initialise default configuration variables
        # modified by commandline arguments, if given
        self.provconf = ProvConfiguration(self, **self.commandline_arguments)

        self.logger.info("Starting Providentia dashboard...")

        # update variables from config file (if available)
        self.from_conf = False
        self.current_config = {}

        if self.config != "":
            read_conf = False
            if os.path.exists(self.config):
                read_conf = True
            else:
                if os.path.exists(join(self.config_dir, self.config)):
                    self.config = join(self.config_dir, self.config)
                    read_conf = True

            if read_conf:
                if "section" in self.commandline_arguments:
                    # config and section defined
                    load_conf(self, fpath=self.config)
                    if self.commandline_arguments["section"] in self.all_sections:
                        self.from_conf = True
                        self.current_config = self.sub_opts[
                            self.commandline_arguments["section"]
                        ]
                        self.section = self.commandline_arguments["section"]
                    else:
                        msg = "Error: The section specified in the command line ({0}) does not exist.".format(
                            self.commandline_arguments["section"]
                        )
                        msg += "\nTip: For subsections, add the name of the parent section followed by an interpunct (·) "
                        msg += "before the subsection name (e.g. SECTIONA·Spain). Available: {0}".format(
                            self.all_sections
                        )
                        self.logger.error(msg)
                        sys.exit(1)
                else:
                    # config defined, section undefined
                    load_conf(self, fpath=self.config)
                    all_sections = self.sub_opts.keys()

                    # if no parent section names are found throw an error
                    if len(all_sections) == 0:
                        error = "Error: No sections were found in the configuration file, make sure to name them using square brackets."
                        self.logger.error(error)
                        sys.exit(1)
                    # if there is only one section, do not ask the user
                    elif len(all_sections) == 1:
                        okpressed = False
                        self.section = list(all_sections)[0]
                    # ask the user for the section
                    else:
                        title = "Sections"
                        msg = "Select section to load"
                        dialog = InputDialog(self, title, msg, all_sections)
                        self.section, okpressed = (
                            dialog.selected_option,
                            dialog.okpressed,
                        )

                        # exit if section is not selected
                        if not okpressed:
                            sys.exit(1)

                    if okpressed or (len(all_sections) == 1):
                        self.from_conf = True
                        self.current_config = self.sub_opts[self.section]

            else:
                # have config, but path does not exist
                error = "Error: The path to the configuration file specified in the command line does not exist."
                self.logger.error(error)
                sys.exit(1)

        # set initial filter species
        self.previous_filter_species = {}
        self.filter_species = {}

        # set initial calibration factor
        self.previous_calibration_factor = {}
        self.calibration_factor = {}

        # update variables from defined config file (if not passed via command line)
        if self.current_config:
            for k, val in self.current_config.items():
                # n_cpus is always passed via command line, either as default or explicit,
                # only read n_cpus from conf if it was not explicitly defined in command line
                if (k not in self.commandline_arguments) or (
                    k == "n_cpus"
                    and self.commandline_arguments["n_cpus_explicit"] == "false"
                ):
                    setattr(self, k, self.provconf.parse_parameter(k, val))

        # now all variables have been parsed, check validity of those, throwing errors where necessary
        self.provconf.check_validity()

        self.logger.info(f"Using {self.n_cpus} CPUs.")
        
        # get operating system specific formatting
        if self.operating_system == "Mac":
            self.formatting_dict = yaml.safe_load(
                open(join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_mac.yaml"))
            )
        elif self.operating_system == "Linux":
            self.formatting_dict = yaml.safe_load(
                open(join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_linux.yaml"))
            )
        elif self.operating_system == "Windows":
            self.formatting_dict = yaml.safe_load(
                open(
                    join(PROVIDENTIA_ROOT, "settings/internal/stylesheet_windows.yaml")
                )
            )

        # load characteristics per plot type
        # check for self defined plot characteristics file
        if self.plot_characteristics_filename == "":
            self.plot_characteristics_filename = join(
                PROVIDENTIA_ROOT, "settings/plot_characteristics.yaml"
            )
        plot_characteristics = yaml.safe_load(open(self.plot_characteristics_filename))
        self.plot_characteristics_templates = expand_plot_characteristics(
            plot_characteristics, "dashboard", engine="matplotlib"
        )

        # arguments are only local
        self.full_window_geometry = None

        # generate file trees if needed
        generate_file_trees(self)

        # initialise DataReader
        self.datareader = DataReader(self)

        # update map z combobox fields based on data in memory
        # generate lists of basic and basis+bias statistics for using in the z statistic combobox
        if not hasattr(self, "basic_z_stats"):
            self.basic_z_stats = np.array(
                list(
                    OrderedDict(
                        sorted(self.basic_stats.items(), key=lambda x: x[1]["order"])
                    ).keys()
                )
            )
        if not hasattr(self, "basic_and_bias_z_stats"):
            self.basic_and_bias_z_stats = np.append(
                self.basic_z_stats,
                list(
                    OrderedDict(
                        sorted(self.modbias_stats.items(), key=lambda x: x[1]["order"])
                    ).keys()
                ),
            )
        
        # initialise UI
        self.init_ui()

        # setup callback events upon resizing/moving of Providentia window
        self.resized.connect(self.get_geometry)
        self.move.connect(self.get_geometry)

        # show delayed warnings
        time.sleep(0.1)
        self.delay = False
        for msg in self.delayed_warnings:
            show_message(self, msg)

    def resizeEvent(self, event):
        """
        Handle window resize events and emit the resized signal.

        This method overrides the default PyQt5 `resizeEvent` function to
        trigger custom logic, such as calling `get_geometry`. By emitting
        the `resized` signal before passing the event to the superclass,
        it ensures all connected components are notified of the change
        during the resize operation.

        Parameters
        ----------
        event : QResizeEvent
            The resize event object containing the old and new sizes
            of the widget.

        Returns
        -------
        None
            The result of the parent class `resizeEvent` implementation.
        """

        self.resized.emit()

        return super(Dashboard, self).resizeEvent(event)

    def moveEvent(self, event):
        """
        Handle window move events and emit the move signal.

        This method overrides the default PyQt5 `moveEvent` function to
        trigger custom logic, such as updating geometry tracking via
        `get_geometry`. It emits the custom `move` signal before passing
        the event to the superclass to ensure the application state
        remains synchronised with the window's screen position.

        Parameters
        ----------
        event : QMoveEvent
            The move event object containing the old and new positions
            of the widget.

        Returns
        -------
        None
            The result of the parent class `moveEvent` implementation.
        """

        self.move.emit()

        return super(Dashboard, self).moveEvent(event)

    def closeEvent(self, event):
        """
        Show warning on close if interpolation jobs are in queue or running.

        This method overrides the default PyQt5 `closeEvent` function to
        trigger custom logic.

        Parameters
        ----------
        event : QCloseEvent
            The close event object.
        """

        if hasattr(self, "active_interpolations") and self.active_interpolations:
            reply = QtWidgets.QMessageBox.warning(
                self,
                "Interpolations in progress",
                "There are still interpolation jobs queued or running.\n"
                "Closing the dashboard will not cancel those jobs.\n"
                "Click OK to close the dashboard or Cancel to keep it open.",
                QtWidgets.QMessageBox.Ok | QtWidgets.QMessageBox.Cancel,
                QtWidgets.QMessageBox.Cancel,
            )

            if reply == QtWidgets.QMessageBox.Cancel:
                event.ignore()
                return

        event.accept()

    def get_geometry(self):
        """
        Update the current geometry of the main Providentia window and buttons.
        """

        # get geometry of full window
        self.full_window_geometry = copy.deepcopy(self.frameGeometry())

        # update geometry of qt elements
        self.update_qt_elements_geometry(resize=True)

    def show_date_picker(self, line_edit):
        """
        Show date picker under a start/end date field.

        Parameters
        ----------
        line_edit : QtWidgets.QLineEdit
            Start or end date field (YYYYMMDD)
        """

        self.date_picker_line_edit = line_edit

        # get date in edit line field
        date = QtCore.QDate.fromString(line_edit.text(), "yyyyMMdd")

        # if date on edit line field is not valid, show last read date in calendar
        if not date.isValid():
            last_read_date = self.start_date if line_edit == self.le_start_date else self.end_date
            date = QtCore.QDate.fromString(str(last_read_date), "yyyyMMdd")

        # end date must be after start date (end date is not included in the period read)
        start_date = QtCore.QDate.fromString(self.le_start_date.text(), "yyyyMMdd")
        end_date = QtCore.QDate.fromString(self.le_end_date.text(), "yyyyMMdd")
        minimum_date_time, maximum_date_time = None, None

        # minimum end date is one day after start date
        if (line_edit == self.le_end_date) and start_date.isValid():
            minimum_date_time = QtCore.QDateTime(start_date.addDays(1), QtCore.QTime(0, 0), QtCore.Qt.UTC)
        # maximum start date is one day before end date
        elif (line_edit == self.le_start_date) and end_date.isValid():
            maximum_date_time = QtCore.QDateTime(end_date.addDays(-1), QtCore.QTime(0, 0), QtCore.Qt.UTC)

        # show date picker in dropdown position
        self.date_picker.show_at(
            line_edit.mapToGlobal(QtCore.QPoint(0, line_edit.height())),
            QtCore.QDateTime(date, QtCore.QTime(0, 0), QtCore.Qt.UTC),
            minimum_date_time,
            maximum_date_time,
        )

    def handle_date_picker_selection(self, date_time):
        """
        Write date selected in date picker into start/end date field.

        Parameters
        ----------
        date_time : QtCore.QDateTime
            Selected date
        """

        self.date_picker_line_edit.setText(date_time.toString("yyyyMMdd"))

    def update_qt_elements_geometry(
        self, plot_types="ALL", positions=[1, 2, 3, 4, 5], resize=False
    ):
        """
        Update the proportional geometry of canvas Qt elements based on window size.

        Parameters
        ----------
        plot_types : str or list, optional
            A list of active plot types to update, or 'ALL' to target all
            predefined dashboard positions. Defaults to 'ALL'.
        positions : list, optional
            The numerical dashboard positions to be updated.
            Defaults to [1, 2, 3, 4, 5].
        resize : bool, optional
            If True, the geometry for full and partial canvas covers and
            layout selector buttons will also be recalculated.
            Defaults to False.
        """

        # get dashboard and canvas pixels
        full_window_height = self.full_window_geometry.height()
        canvas_width = self.mpl_canvas.frameGeometry().width()
        canvas_height = self.mpl_canvas.frameGeometry().height()

        if plot_types == "ALL":
            plot_types = [
                self.position_1,
                self.position_2,
                self.position_3,
                self.position_4,
                self.position_5,
            ]
            show_buttons = False
        else:
            show_buttons = True

        # iterate through active dashboard plots
        for position, plot_type in zip(positions, plot_types):
            # gather menu, save buttons and elements for plot type
            for menu_button, save_button, save_data_button, element in zip(
                self.mpl_canvas.menu_buttons,
                self.mpl_canvas.save_buttons,
                self.mpl_canvas.save_data_buttons,
                self.mpl_canvas.elements,
            ):
                menu_plot_type = menu_button.objectName().split("_menu")[0]
                menu_plot_type = correct_plot_type_name(menu_plot_type)

                # proceed once have objects for plot type
                # if plot type is None the axes and are initalising the qt element geometry
                # then as there are no menu buttons for these cases, there are axes formatting issues.
                # as a workaround set the plot type to be timeseries
                if (plot_type == menu_plot_type) or (
                    (plot_type in ["None"]) & (menu_plot_type == "timeseries")
                ):
                    # get position of menu button (set in 1848 x 1016 resolution)
                    x = self.mpl_canvas.plot_characteristics_templates["general"][
                        "settings_menu"
                    ]["position_" + str(position)]["x"]
                    y = self.mpl_canvas.plot_characteristics_templates["general"][
                        "settings_menu"
                    ]["position_" + str(position)]["y"]

                    # calculate proportional position for different screen resolution
                    x = int((x * canvas_width) / 1848)
                    y = int((y * canvas_height) / 1016)

                    # get button geometries (old and new)
                    old_button_geometry = QtCore.QRect(
                        menu_button.x(), menu_button.y(), 18, 18
                    )
                    new_button_geometry = QtCore.QRect(x, y, 18, 18)

                    # set menu and save button geometry
                    if plot_type not in ["None"]:
                        # apply new geometry to menu and save buttons
                        menu_button.setGeometry(new_button_geometry)
                        save_button.setGeometry(
                            int(menu_button.x() - ((30 * canvas_width) / 1848)),
                            int(menu_button.y()),
                            20,
                            20,
                        )
                        save_data_button.setGeometry(
                            int(menu_button.x() - ((60 * canvas_width) / 1848)),
                            int(menu_button.y()),
                            20,
                            20,
                        )

                        # show buttons if active
                        if show_buttons:
                            if plot_type != "metadata":
                                menu_button.show()
                                save_button.show()
                            save_data_button.show()

                        # apply new geometry to container elements
                        for sub_element in element:
                            if isinstance(sub_element, dict):
                                for sub_sub_element in sub_element.values():
                                    sub_sub_element.setGeometry(
                                        sub_sub_element.x()
                                        - old_button_geometry.x()
                                        + new_button_geometry.x(),
                                        sub_sub_element.y()
                                        - old_button_geometry.y()
                                        + new_button_geometry.y(),
                                        sub_sub_element.width(),
                                        sub_sub_element.height(),
                                    )
                            else:
                                sub_element.setGeometry(
                                    sub_element.x()
                                    - old_button_geometry.x()
                                    + new_button_geometry.x(),
                                    sub_element.y()
                                    - old_button_geometry.y()
                                    + new_button_geometry.y(),
                                    sub_element.width(),
                                    sub_element.height(),
                                )

                    # apply new geometry to layout button and canvas covers (if are resizing)
                    if resize:
                        # apply new geometry to full canvas covers
                        if position == 1:
                            self.mpl_canvas.canvas_cover.setGeometry(
                                0, 0, canvas_width, canvas_height
                            )
                            
                            # place map controls under the colourbar
                            cb_bbox = self.mpl_canvas.plot_axes["cb"].get_position()
                            gap = int((45 * canvas_height) / 1016)

                            date_range_x = int(cb_bbox.x0 * canvas_width)
                            date_range_y = int((1 - cb_bbox.y0) * canvas_height) + gap
                            date_range_width = int(cb_bbox.width * canvas_width)
                            date_range_height = 24

                            self.mpl_canvas.map_date_range.setGeometry(
                                date_range_x,
                                date_range_y,
                                date_range_width,
                                date_range_height,
                            )

                        else:
                            # apply new geometry to layout button
                            cb_position = getattr(
                                self, "cb_position_{}".format(position)
                            )
                            # layout selector at position 2 needs to be further from menu
                            if position == 2:
                                width_diff = 910
                            else:
                                width_diff = 560
                            height_diff = 1
                            new_x = int(
                                new_button_geometry.x()
                                - ((width_diff * canvas_width) / 1848)
                            )
                            new_y = int(
                                new_button_geometry.y()
                                + ((height_diff * canvas_height) / 1016)
                            )

                            cb_position.move(new_x, new_y)

                            # apply new geometry to partial canvas covers
                            if position == 2:
                                canvas_x = int(new_x - ((75 * canvas_width) / 1848))
                                self.mpl_canvas.top_right_canvas_cover.setGeometry(
                                    canvas_x,
                                    new_y,
                                    canvas_width - canvas_x,
                                    canvas_height - new_y,
                                )
                            elif position == 3:
                                self.mpl_canvas.lower_canvas_cover.setGeometry(
                                    0, new_y, canvas_width, canvas_height - new_y
                                )

                    break

    def init_ui(self):
        """Initialise the user interface layout, widgets, and signal connections."""

        # set window title
        self.window_title = "Providentia"
        self.setWindowTitle(self.window_title)

        # add logo as icon
        self.setWindowIcon(QtGui.QIcon(join(PROVIDENTIA_ROOT, "assets/logo.png")))

        # create parent layout to pull together a configuration bar,
        # a MPL navigation toolbar, and a MPL canvas of plots
        parent_layout = QtWidgets.QVBoxLayout()

        # define spacing/margin variables
        parent_layout.setSpacing(0)
        parent_layout.setContentsMargins(0, 0, 0, 0)

        # setup configuration bar with combo boxes, input boxes and buttons
        # use a gridded layout to place objects
        config_bar = QtWidgets.QGridLayout()

        # define spacing/margin variables
        config_bar.setHorizontalSpacing(3)
        config_bar.setVerticalSpacing(1)
        config_bar.setContentsMargins(5, 0, 0, 0)
        config_bar.setAlignment(QtCore.Qt.AlignLeft)

        # add one more horizontal layout
        hbox = QtWidgets.QHBoxLayout()

        # data selection section
        self.lb_general_selection = set_formatting(
            QtWidgets.QLabel(self, text="General"),
            self.formatting_dict["menu_title"],
        )
        self.switch = set_formatting(
            MultiSwitch(
                self,
                ["BOTH", "OBS", "MODEL"],
                highlight_color=self.plot_characteristics_templates["general"]["highlight_color"],
                tooltips={
                    "BOTH": "See observations and models",
                    "OBS": "See observations only",
                    "MODEL": "See models only",
                },
            ),
            self.formatting_dict["menu_multiswitch"],
        )
        self.switch.setToolTip("See observations, models or both")
        two_row_height = (20 * 2 + config_bar.spacing())
        self.switch.setFixedHeight(two_row_height)

        self.le_start_date = set_formatting(
            DateLineEdit(self), self.formatting_dict["menu_lineedit"]
        )
        self.le_start_date.setToolTip("Set data start date: YYYY-MM-DD")
        self.le_end_date = set_formatting(
            DateLineEdit(self), self.formatting_dict["menu_lineedit"]
        )
        self.le_end_date.setToolTip("Set data end date: YYYY-MM-DD")

        # add calendar icon inside start and end date fields to open date picker
        self.date_picker = DateTimePicker(
            self,
            highlight_color=self.plot_characteristics_templates["general"]["highlight_color"],
            show_clock=False,
        )
        self.date_picker.accepted.connect(self.handle_date_picker_selection)
        self.date_picker_line_edit = None
        for line_edit in [self.le_start_date, self.le_end_date]:
            picker_action = line_edit.addAction(
                QtGui.QIcon(join(CURRENT_PATH, "resources/calendar_icon.png")),
                QtWidgets.QLineEdit.TrailingPosition,
            )
            picker_action.setToolTip("Select date")
            picker_action.triggered.connect(
                lambda _, line_edit=line_edit: self.show_date_picker(line_edit)
            )

        self.cb_resolution = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_resolution.setToolTip("Select temporal resolution of data")

        self.cb_matrix = set_formatting(
            CheckableComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_matrix.setToolTip("Select data matrix/es")

        self.cb_species = set_formatting(
            CheckableComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_species.setToolTip("Select species")

        # date fields need 110px to show full YYYY-MM-DD, widen whole date columns in GENERAL
        for element in [self.le_start_date, self.le_end_date, 
                        self.cb_matrix, self.cb_species, 
                        self.cb_resolution]:
            element.setFixedWidth(110)

        self.vertical_splitter_1 = QVLine()
        self.vertical_splitter_1.setMaximumWidth(20)

        # observations selection section
        self.lb_obs_selection = set_formatting(
            QtWidgets.QLabel(self, text="Observations"),
            self.formatting_dict["menu_title"],
        )

        self.cb_ghost_version = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_ghost_version.setToolTip("Select GHOST version")

        self.cb_ghost_features = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_ghost_features.setToolTip("Select GHOST features")

        self.cb_observations = set_formatting(
            CheckableComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_observations.setToolTip(
            "Select observations. "
            "Names starting with * indicate non-GHOST datasets"
        )

        self.bu_QA = set_formatting(
            QtWidgets.QPushButton("QA", self), self.formatting_dict["menu_button"]
        )
        self.bu_QA.setToolTip(
            "Select standardised quality assurance flags to filter by"
        )
        self.bu_flags = set_formatting(
            QtWidgets.QPushButton("FLAGS", self), self.formatting_dict["menu_button"]
        )
        self.bu_flags.setToolTip(
            "Select standardised data reporter provided flags to filter by"
        )

        self.bu_multispecies = set_formatting(
            QtWidgets.QPushButton("SPECIES", self), self.formatting_dict["menu_button"]
        )
        self.bu_multispecies.setToolTip("Select species data to filter by")

        self.vertical_splitter_2 = QVLine()
        self.vertical_splitter_2.setMaximumWidth(20)

        # models selection section
        self.lb_mod_selection = set_formatting(
            QtWidgets.QLabel(self, text="Models"),
            self.formatting_dict["menu_title"],
        )

        self.bu_models = set_formatting(
            QtWidgets.QPushButton("MODELS", self), self.formatting_dict["menu_button"]
        )
        self.bu_models.setToolTip("Select model/s data to read")

        self.bu_read = set_formatting(
            QtWidgets.QPushButton("READ", self),
            self.formatting_dict["menu_button"],
            extra_arguments={"color": "green"},
        )
        self.bu_read.setToolTip("Read selected configuration of data into memory")

        self.vertical_splitter_3 = QVLine()
        self.vertical_splitter_3.setMaximumWidth(20)

        # filters section
        self.lb_data_filter = set_formatting(
            QtWidgets.QLabel(self, text="Filters"), self.formatting_dict["menu_title"]
        )
        self.lb_data_filter.setToolTip("Select criteria to filter data by")
        self.bu_rep = set_formatting(
            QtWidgets.QPushButton("COVERAGE", self), self.formatting_dict["menu_button"]
        )
        self.bu_rep.setToolTip("Select data coverage to apply")
        self.bu_meta = set_formatting(
            QtWidgets.QPushButton("METADATA", self), self.formatting_dict["menu_button"]
        )
        self.bu_meta.setToolTip("Select metadata to filter by")
        self.bu_reset = set_formatting(
            QtWidgets.QPushButton("RESET", self),
            self.formatting_dict["menu_button"],
            extra_arguments={"color": "red"},
        )
        self.bu_reset.setToolTip("Reset filter fields to initial values")
        self.bu_period = set_formatting(
            QtWidgets.QPushButton("PERIOD", self), self.formatting_dict["menu_button"]
        )
        self.bu_period.setToolTip("Select data in specific periods")
        self.bu_filter = set_formatting(
            QtWidgets.QPushButton("FILTER", self),
            self.formatting_dict["menu_button"],
            extra_arguments={"color": "blue"},
        )
        self.bu_filter.setToolTip("Filter data")
        self.lb_data_bounds = set_formatting(
            QtWidgets.QLabel(self, text="Bounds"), self.formatting_dict["menu_label"]
        )
        self.lb_data_bounds.setToolTip("Set lower/upper bounds of data")
        self.le_minimum_value = set_formatting(
            QtWidgets.QLineEdit(self), self.formatting_dict["menu_lineedit"]
        )
        self.le_minimum_value.setToolTip("Set lower bound of data")
        self.le_maximum_value = set_formatting(
            QtWidgets.QLineEdit(self), self.formatting_dict["menu_lineedit"]
        )
        self.le_maximum_value.setToolTip("Set upper bound of data")
        self.vertical_splitter_4 = QVLine()
        self.vertical_splitter_4.setMaximumWidth(20)

        # statistical calculation section
        self.lb_statistic = set_formatting(
            QtWidgets.QLabel(self, text="Statistics"),
            self.formatting_dict["menu_title"],
        )
        self.lb_statistic.setToolTip("Select the type of statistical calculation")
        self.lb_statistic_mode = set_formatting(
            QtWidgets.QLabel(self, text="Mode"), self.formatting_dict["menu_label"]
        )
        self.lb_statistic_mode.setToolTip("Select statistical calculation mode")
        self.cb_statistic_mode = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_statistic_mode.setToolTip("Select statistical calculation mode")
        self.lb_statistic_aggregation = set_formatting(
            QtWidgets.QLabel(self, text="Aggregation"),
            self.formatting_dict["menu_label"],
        )
        self.lb_statistic_aggregation.setToolTip(
            "Select statistic for spatial aggregation"
        )
        self.cb_statistic_aggregation = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_statistic_aggregation.setToolTip(
            "Select statistic for spatial aggregation"
        )
        self.vertical_splitter_5 = QVLine()
        self.vertical_splitter_5.setMaximumWidth(20)

        # colocation section
        self.lb_colocate = set_formatting(
            QtWidgets.QLabel(self, text="Colocation"),
            self.formatting_dict["menu_title"],
        )
        self.lb_colocate.setToolTip("Set colocation")
        self.ch_colocate = set_formatting(
            QtWidgets.QCheckBox("Temporal"), self.formatting_dict["menu_checkbox"]
        )
        self.ch_colocate.setToolTip("Temporally colocate observational/model data")
        self.vertical_splitter_6 = QVLine()
        self.vertical_splitter_6.setMaximumWidth(20)

        # resampling section
        self.lb_resampling = set_formatting(
            QtWidgets.QLabel(self, text="Resampling"),
            self.formatting_dict["menu_title"],
        )
        self.lb_resampling.setToolTip("Set resampling options")
        self.cb_resampling_resolution = set_formatting(
            ComboBox(self), self.formatting_dict["menu_combobox"]
        )
        self.cb_resampling_resolution.setToolTip(
            "Select temporal resolution to resample the data to"
        )
        self.vertical_splitter_7 = QVLine()
        self.vertical_splitter_7.setMaximumWidth(20)

        # station selection section
        self.lb_station_selection = set_formatting(
            QtWidgets.QLabel(self, text="Site Selection"),
            self.formatting_dict["menu_title"],
        )
        self.lb_station_selection.setToolTip("Select stations")
        self.ch_select_all = set_formatting(
            QtWidgets.QCheckBox("All"), self.formatting_dict["menu_checkbox"]
        )
        self.ch_select_all.setToolTip("Select all stations")
        self.ch_intersect = set_formatting(
            QtWidgets.QCheckBox("Intersect"), self.formatting_dict["menu_checkbox"]
        )
        self.ch_intersect.setToolTip(
            "Select stations that intersect with all loaded model domains"
        )
        self.ch_extent = set_formatting(
            QtWidgets.QCheckBox("Extent"), self.formatting_dict["menu_checkbox"]
        )
        self.ch_extent.setToolTip("Select stations that are within the map extent")

        # position objects on gridded configuration bar
        # data selection section
        config_bar.addWidget(self.lb_general_selection, 0, 0, 1, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.switch, 1, 0, 2, 1, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        config_bar.addWidget(self.le_start_date, 1, 1, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.le_end_date, 1, 2, QtCore.Qt.AlignLeft)        
        config_bar.addWidget(self.cb_resolution, 1, 3, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_matrix, 2, 1, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_species, 2, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_1, 0, 5, 3, 1, QtCore.Qt.AlignLeft)

        # observations
        config_bar.addWidget(self.lb_obs_selection, 0, 6, 1, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_ghost_version, 1, 6, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_observations, 1, 7, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_ghost_features, 1, 8, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_QA, 2, 6, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_flags, 2, 7, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_multispecies, 2, 8, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_2, 0, 9, 3, 1, QtCore.Qt.AlignLeft)

        # models
        config_bar.addWidget(self.lb_mod_selection, 0, 10, 1, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_models, 1, 10, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_read, 3, 10, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_3, 0, 11, 4, 1, QtCore.Qt.AlignLeft)

        # filters section
        config_bar.addWidget(self.lb_data_filter, 0, 12, 1, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.lb_data_bounds, 1, 12, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.le_minimum_value, 1, 13, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.le_maximum_value, 1, 14, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_rep, 2, 12, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_period, 2, 13, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_meta, 2, 14, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_reset, 3, 13, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.bu_filter, 3, 14, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_4, 0, 15, 4, 1, QtCore.Qt.AlignLeft)

        # station aggregation section
        config_bar.addWidget(self.lb_statistic, 0, 16, 1, 2, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.lb_statistic_mode, 1, 16, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.lb_statistic_aggregation, 2, 16, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_statistic_mode, 1, 17, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.cb_statistic_aggregation, 2, 17, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_5, 0, 18, 4, 1, QtCore.Qt.AlignLeft)

        # colocation section
        config_bar.addWidget(self.lb_colocate, 0, 19, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.ch_colocate, 1, 19, 1, 1, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.vertical_splitter_6, 0, 20, 4, 1, QtCore.Qt.AlignLeft)

        # resampling section
        config_bar.addWidget(self.lb_resampling, 0, 21, 1, 1, QtCore.Qt.AlignLeft)
        config_bar.addWidget(
            self.cb_resampling_resolution, 1, 21, 1, 1, QtCore.Qt.AlignLeft
        )
        config_bar.addWidget(self.vertical_splitter_7, 0, 22, 4, 1, QtCore.Qt.AlignLeft)

        # station selection section
        config_bar.addWidget(self.lb_station_selection, 0, 23, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.ch_select_all, 1, 23, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.ch_intersect, 2, 23, QtCore.Qt.AlignLeft)
        config_bar.addWidget(self.ch_extent, 3, 23, QtCore.Qt.AlignLeft)

        # enable dynamic updating of specific configuration bar fields
        self.switch.stateChanged.connect(self.handle_switch_option_change)
        self.cb_observations.currentTextChanged.connect(self.handle_config_bar_params_change)
        self.cb_resolution.currentTextChanged.connect(
            self.handle_config_bar_params_change
        )
        self.cb_matrix.currentTextChanged.connect(self.handle_config_bar_params_change)
        self.cb_species.currentTextChanged.connect(self.handle_config_bar_params_change)
        self.le_start_date.dateTextChanged.connect(self.handle_config_bar_params_change)
        self.le_end_date.dateTextChanged.connect(self.handle_config_bar_params_change)
        self.cb_statistic_mode.currentTextChanged.connect(
            self.handle_config_bar_params_change
        )
        self.cb_ghost_version.currentTextChanged.connect(self.handle_config_bar_params_change)
        self.cb_ghost_features.currentTextChanged.connect(self.handle_config_bar_params_change)

        # setup pop-up window menu tree for flags, qa, models,
        # % data coverage, data periods and metadata
        init_flags(self)
        init_qa(self)
        init_models(self)
        init_multispecies(self)
        init_coverage(self)
        init_period(self)
        self.metadata_vars_to_read = []
        init_metadata(self)

        # Setup MPL canvas of plots
        # set variable that blocks updating of MPL canvas until some data has been read
        self.block_MPL_canvas_updates = True
        self.mpl_canvas = Canvas(self)

        # initialise configuration bar fields
        self.config_bar_initialisation = True
        self.update_configuration_bar_fields()
        self.config_bar_initialisation = False

        # initialise multispecies tab
        self.multispecies_initialisation = True

        # launch with configuration file?
        if self.from_conf:
            # read and filter
            self.handle_data_selection_update()

            # update multispecies menu from conf
            multispecies_conf(self)

            # reset from_conf variable to False after reading and filtering is complete
            self.from_conf = False

        # enable pop up configuration windows
        self.bu_flags.clicked.connect(
            partial(self.generate_pop_up_window, self.flag_menu)
        )
        self.bu_QA.clicked.connect(partial(self.generate_pop_up_window, self.qa_menu))
        self.bu_models.clicked.connect(
            partial(self.generate_pop_up_window, self.models_menu)
        )
        self.bu_multispecies.clicked.connect(
            partial(self.generate_pop_up_window, self.multispecies_menu)
        )
        self.bu_meta.clicked.connect(
            partial(self.generate_pop_up_window, self.metadata_menu)
        )
        self.bu_rep.clicked.connect(
            partial(self.generate_pop_up_window, self.coverage_menu)
        )
        self.bu_period.clicked.connect(
            partial(self.generate_pop_up_window, self.period_menu)
        )

        # Enable interactivity of functions which update MPL canvas
        # enable READ button
        self.bu_read.clicked.connect(self.handle_data_selection_update)

        # enable RESET button
        self.bu_reset.clicked.connect(self.reset_options)

        # enable FILTER button
        self.bu_filter.clicked.connect(self.mpl_canvas.handle_data_filter_update)

        # enable statistical calculation mode changing
        self.cb_statistic_mode.currentTextChanged.connect(
            self.mpl_canvas.handle_statistic_mode_update
        )

        # enable statistical aggregation update
        self.cb_statistic_aggregation.currentTextChanged.connect(
            self.mpl_canvas.handle_statistic_aggregation_update
        )

        # enable interactivity of temporal colocation checkbox
        self.ch_colocate.stateChanged.connect(
            self.mpl_canvas.handle_temporal_colocate_update
        )

        # enable resampling by changing the temporal resolution
        self.cb_resampling_resolution.currentTextChanged.connect(
            self.mpl_canvas.handle_resampling_update
        )

        # enable interactivity of station selection checkboxes
        self.ch_select_all.stateChanged.connect(self.mpl_canvas.select_all_stations)
        self.ch_intersect.stateChanged.connect(
            self.mpl_canvas.select_intersect_stations
        )
        self.ch_extent.stateChanged.connect(self.mpl_canvas.select_extent_stations)

        # Generate MPL navigation toolbar
        self.navi_toolbar = NavigationToolbar(
            read_instance=self, canvas_instance=self.mpl_canvas
        )
        self.navi_toolbar._nav_stack.push(
            WeakKeyDictionary(
                {
                    self.mpl_canvas.plot_axes["map"]: (
                        self.mpl_canvas.plot_axes["map"]._get_view(),
                        (
                            self.mpl_canvas.plot_axes["map"]
                            .get_position(True)
                            .frozen(),
                            self.mpl_canvas.plot_axes["map"].get_position().frozen(),
                        ),
                    )
                }
            )
        )

        # position navigation toolbar in parent layout
        hbox.addWidget(self.navi_toolbar)

        # add config bar and hbox to parent frame
        parent_layout.addLayout(config_bar)
        parent_layout.addLayout(hbox)

        # add MPL canvas of plots to parent frame
        parent_layout.addWidget(self.mpl_canvas)

        # set finalised layout
        self.setLayout(parent_layout)

        # set minimum height to avoid error 'box_aspect' and 'fig_aspect' must be positive
        self.setMinimumHeight(650)

        # show dashboard. How to do this is different per system
        if self.operating_system == "Mac":
            self.showMaximized()
            self.get_geometry()
        elif self.operating_system == "Linux":
            self.show()
            self.showMaximized()
        elif self.operating_system == "Windows":
            self.show()
            self.showMaximized()

    def generate_pop_up_window(self, menu_root):
        """
        Initialise and display a synchronised pop-up configuration window.

        Parameters
        ----------
        menu_root : QWidget
            The root menu object or identifier used to populate the
            pop-up window content.
        """

        self.pop_up_window = PopUpWindow(self, menu_root, [], self.full_window_geometry)

    def set_combobox_options(self, available_options, combobox_type, recovery_hint=None):
        """
        Set the available options in a combobox and synchronise the selected values.

        Parameters
        ----------
        available_options : list
            List of available options (e.g. ['3hourly'] for resolution) in checkable combobox
        combobox_type : str
            Combobox type (resolution, matrix, ghost_version, ghost_features)
        """

        selected_cb = getattr(self, f"cb_{combobox_type}")
        selected_values = getattr(self, f"selected_{combobox_type}")

        selected_cb.addItems(available_options)

        # no options at all
        if not available_options and recovery_hint is not None:
            setattr(self, f"selected_{combobox_type}", "")
            msg = f"No {combobox_type.lower()} is available for the current selection."
            msg += f" {recovery_hint}"
            if self.from_conf:
                self.logger.error(msg)
                sys.exit(1)
            else:
                show_message(self, msg)
                self.no_data_to_read = True
                self.bu_read.setToolTip(msg)
                self.disable_element(self.bu_read, "button")
                self.block_config_bar_handling_updates = False
                self.block_MPL_canvas_updates = False
                return False
        
        if selected_values in available_options:
            selected_cb.setCurrentText(selected_values)
        else:
            if combobox_type == "ghost_version":
                combobox_str = 'GHOST version'
            elif combobox_type == "ghost_features":
                combobox_str = 'GHOST features'
            else:
                combobox_str = combobox_type.capitalize()
            if selected_values:
                msg = f'{combobox_str} "{selected_values}" is not available.'
            else:
                msg = f"{combobox_str} is empty."
            if self.from_conf:
                self.logger.error(msg)
                sys.exit(1)
            else:
                if selected_cb.currentText():
                    msg += f" Choosing {selected_cb.currentText()} as it is the first option in the dropdown."
                show_message(self, msg)
                setattr(
                    self,
                    f"selected_{combobox_type}",
                    selected_cb.currentText()
                )
        
        return True

    def set_checkable_combobox_options(self, available_options, combobox_type, recovery_hint, select_first_option=True):
        """
        Set the available options in a checkable combobox and synchronise the selected values.

        Parameters
        ----------
        available_options : list
            List of available options (e.g. ['sconco3', 'sconcno2'] for species) in checkable combobox
        combobox_type : str
            Combobox type (e.g. species, network)
        recovery_hint : str
            Message shown when there are no options
        select_first_option : bool
            If none of the selected values is available, select the first option (default),
            or select nothing and ask the user to select one
        """

        selected_cb = getattr(self, f"cb_{combobox_type}")
        selected_values = getattr(self, f"selected_{combobox_type}")

        # update field
        selected_cb.addItems(available_options)

        # no options at all
        if not available_options:
            setattr(self, f"selected_{combobox_type}", "")
            msg = f"No {combobox_type.lower()} available for the current selection."
            msg += f" {recovery_hint}"
            if self.from_conf:
                self.logger.error(msg)
                sys.exit(1)
            else:
                show_message(self, msg)
                self.no_data_to_read = True
                self.bu_read.setToolTip(msg)
                self.disable_element(self.bu_read, "button")
                self.block_config_bar_handling_updates = False
                self.block_MPL_canvas_updates = False
                return False
    
        # convert string to list if needed
        # for species: "sconcno2, sconco3" -> ["sconcno2", "sconco3"]
        if isinstance(selected_values, str):
            selected_values = [
                value.strip()
                for value in selected_values.split(",")
            ]
            setattr(self, f"selected_{combobox_type}", selected_values)

        # message about the selection, shown once the menu shows the new selection
        msg_to_show = None

        # get options that are not available in data directories
        missing_values = [
            value
            for value in selected_values
            if value not in available_options
        ]
        if missing_values:
            combobox_str = combobox_type.capitalize()
            if any(missing_values):
                quoted_values = ", ".join(f'"{value}"' for value in missing_values)
                msg = f"{combobox_str} {quoted_values} is not available."
            else:
                msg = f"{combobox_str} is empty."
            if self.from_conf:
                self.logger.error(msg)
                sys.exit(1)
            else:
                # keep whichever previously selected values are still valid
                still_valid_values = [v for v in selected_values if v not in missing_values]
                if still_valid_values:
                    selected_values = still_valid_values
                    msg += f" Keeping {', '.join(still_valid_values)}."
                elif selected_cb.currentText() and select_first_option:
                    msg += f" Choosing {selected_cb.currentText()} as it is the first option in the dropdown."
                    selected_values = [selected_cb.currentText()]
                else:
                    msg += f" Please select a {combobox_type.lower()}."
                    selected_values = []
                msg_to_show = msg
                setattr(
                    self,
                    f"selected_{combobox_type}",
                    selected_values
                )

        # check in available values if there is any value that needs to be selected
        for i, species in enumerate(available_options):
            selected_cb.model().item(i).setCheckState(
                QtCore.Qt.Checked
                if species in selected_values
                else QtCore.Qt.Unchecked
            )

        # the text only follows a change of a check state, and none changes when nothing is selected
        selected_cb.updateText()

        # after the menu shows the new selection, as the message waits for the user to close it
        if msg_to_show is not None:
            show_message(self, msg_to_show)

        return True

    def update_configuration_bar_fields(self):
        """Initialise or synchronise all configuration bar widgets and their available options."""

        # set variable to block interactive handling while updating config bar parameters
        self.block_config_bar_handling_updates = True

        # set variable to avoid updating the canvas while updating config bar parameters
        self.block_MPL_canvas_updates = True

        # reset per-session legend display name overrides (see
        # Legend.get_display_label() in dashboard/components/legend.py) - this
        # function runs on every
        # data load/reload, so a custom legend name doesn't survive one,
        # by design
        self.legend_label_overrides = {}

        # set some default configuration values when initialising config bar
        if self.config_bar_initialisation:
            # set initial selected start-end date
            self.le_start_date.setText(str(self.start_date))
            self.le_end_date.setText(str(self.end_date))
            self.date_range_has_changed = False

            self.ghost_version_has_changed = False

            # initialise resampling resolution combobox
            self.cb_resampling_resolution.addItems([self.resampling_resolution])

            # set temporal colocation tickbox
            if self.temporal_colocation:
                self.ch_colocate.setCheckState(QtCore.Qt.Checked)
            else:
                self.ch_colocate.setCheckState(QtCore.Qt.Unchecked)

            # set some intital variables to be None
            self.time_array = None
            self.yearmonths = None
            self.daily_forecast = None
            self.data_labels = []
            self.data_labels_raw = []
            self.previous_chunk_stat = "None"
            self.previous_chunk_resolution = "None"
            self.init_models = []
            self.busy_cursor = Cursor()

            self.performing_read = False

            # set initial station references to be empty dict
            self.station_references = {}

            # set initial selected config variables as set .conf files or defaults
            self.selected_observations = copy.deepcopy(self.network)
            self.selected_resolution = copy.deepcopy(self.resolution)
            # matrix of the first species in the species reference, none if it is not there
            self.selected_matrix = (
                [self.parameter_dictionary[self.species[0]]["matrix"]]
                if self.species[0] in self.parameter_dictionary
                else []
            )
            self.selected_species = copy.deepcopy(self.species)
            self.selected_statistic_mode = copy.deepcopy(self.statistic_mode)
            self.selected_statistic_aggregation = copy.deepcopy(
                self.statistic_aggregation
            )
            self.selected_periodic_statistic_aggregation = copy.deepcopy(
                self.periodic_statistic_aggregation
            )
            self.selected_periodic_statistic_mode = copy.deepcopy(
                self.periodic_statistic_mode
            )
            self.selected_timeseries_statistic_aggregation = copy.deepcopy(
                self.timeseries_statistic_aggregation
            )
            self.selected_filter_species = copy.deepcopy(self.filter_species)
            self.selected_networkspeci = "{}|{}".format(
                self.selected_observations, self.selected_species
            )
            self.selected_ghost_version = copy.deepcopy(self.ghost_version)
            self.selected_ghost_features = copy.deepcopy(self.ghost_features)

            # set initial filter species in widgets as empty dictionaries
            self.selected_widget_network = dict()
            self.selected_widget_matrix = dict()
            self.selected_widget_species = dict()
            self.selected_widget_lower = dict()
            self.selected_widget_upper = dict()
            self.selected_widget_filter_species_fill_value = dict()
            self.selected_widget_apply = dict()
            self.multispecies_active_line_inds = dict()

            # set variable stating first read
            self.first_read = True

            # create dictionary of available observational data inside date range
            get_valid_obs_files_in_date_range(
                self, self.le_start_date.text(), self.le_end_date.text()
            )

            # update qa / flags checkboxes
            self.flag_menu["checkboxes"]["remove_selected"] = copy.deepcopy(self.flags)
            # TODO: Have different selections of qa per species
            self.qa_menu["checkboxes"]["remove_selected"] = copy.deepcopy(
                self.qa_per_species[self.selected_species[0]]
            )


        # if date range or ghost version has changed then update available observational data dictionary
        if self.date_range_has_changed or self.ghost_version_has_changed:
            get_valid_obs_files_in_date_range(
                self, self.le_start_date.text(), self.le_end_date.text()
            )
        
        # if have no available observational data, keep previous selection
        # updating only variable informing that we have no data
        # if the GHOST version has changed and GHOST networks are selected, only GHOST data counts
        # (otherwise no GHOST network would be selected and the GHOST version could not be changed back)
        reading_ghost = self.ghost_version_has_changed and bool(self.selected_observations) and all(
            check_for_ghost(network) for network in self.selected_observations
        )
        if reading_ghost:
            has_data = any(check_for_ghost(network) for network in self.available_observation_data)
        else:
            has_data = len(self.available_observation_data) > 0
        if not has_data:
            self.no_data_to_read = True
            start_date = self.le_start_date.text()
            end_date = self.le_end_date.text()
            # do not show message while dates are being edited (incomplete dates)
            dates_complete = all(
                QtCore.QDate.fromString(line_edit.text(), "yyyyMMdd").isValid()
                for line_edit in [self.le_start_date, self.le_end_date]
            )
            reversed_range = (
                not self.ghost_version_has_changed
                and dates_complete
                and int(start_date) >= int(end_date)
            )
            if self.ghost_version_has_changed:
                msg = (f"No observational data available for GHOST version {self.selected_ghost_version} "
                       f"between {start_date} and {end_date}. Please select a different GHOST version.")
            elif reversed_range:
                msg = (f"Start date {start_date} must be before end date {end_date}. "
                       "Please change the start date or the end date.")
            elif not dates_complete:
                invalid_dates = [
                    f"{date_name} ('{line_edit.text()}')"
                    for date_name, line_edit in [
                        ("start date", self.le_start_date),
                        ("end date", self.le_end_date),
                    ]
                    if not QtCore.QDate.fromString(line_edit.text(), "yyyyMMdd").isValid()
                ]
                msg = f"Invalid {' and '.join(invalid_dates)}. Dates must be given as YYYY-MM-DD."
            else:
                msg = (f"No observational data available between {start_date} and {end_date}. "
                       "Please change the date range.")
            # a reversed range is usually a step while editing the dates, so it is only shown when hovering READ
            show_message(
                self, msg,
                deactivate=reversed_range or (self.date_range_has_changed and not dates_complete)
            )
            self.bu_read.setToolTip(msg)
            
            # after a date change, empty the lists that depend on the data (selected values stay in memory)
            if not self.ghost_version_has_changed:
                self.cb_observations.clear()
                self.cb_resolution.clear()
            
            self.disable_element(self.bu_read, "button")
            self.block_config_bar_handling_updates = False
            self.block_MPL_canvas_updates = False
            return
        else:
            self.no_data_to_read = False

        # initialise/update fields - maintain previously selected values wherever possible
        # clear fields
        self.cb_observations.clear()
        self.cb_resolution.clear()
        self.cb_matrix.clear()
        self.cb_species.clear()
        self.cb_statistic_mode.clear()
        self.cb_statistic_aggregation.clear()
        self.cb_ghost_features.clear()
        self.cb_ghost_version.clear()
        self.mpl_canvas.statsummary_periodic_aggregation.clear()
        self.mpl_canvas.statsummary_periodic_mode.clear()
        self.mpl_canvas.timeseries_stat.clear()


        # get matrices of the species reference (settings/species.yaml)
        available_matrices = sorted(
            {param_dict["matrix"] for param_dict in self.parameter_dictionary.values()}
        )

        # update matrix field
        if not self.set_checkable_combobox_options(available_options=available_matrices,
                                                   combobox_type='matrix',
                                                   recovery_hint='Please select a different matrix or change the date range to include available data.',
                                                   select_first_option=False):
            return
        
        # get species of the selected matrices (all species if none is selected)
        available_species = sorted(
            speci
            for speci, param_dict in self.parameter_dictionary.items()
            if (not self.selected_matrix) or (param_dict["matrix"] in self.selected_matrix)
        )

        # update species field
        self.set_checkable_combobox_options(available_options=available_species,
                                            combobox_type='species',
                                            recovery_hint='Please select a different species or change the date range to include available data.',
                                            select_first_option=False)

        # nothing to read without a matrix or species: READ says which, the other menus stay as they are
        for menu in ["matrix", "species"]:
            if not getattr(self, f"selected_{menu}"):
                self.no_data_to_read = True
                self.bu_read.setToolTip(f"Select {menu} to read data")
                self.disable_element(self.bu_read, "button")
                self.block_config_bar_handling_updates = False
                self.block_MPL_canvas_updates = False
                return

        # get resolutions that have data in the date range for at least one of the selected species,
        # in any network
        available_resolutions = get_resolutions_with_data(
            self.available_observation_data,
            self.selected_matrix,
            self.selected_species,
        )

        # update resolution field
        if not self.set_combobox_options(available_options=available_resolutions,
                                         combobox_type='resolution',
                                         recovery_hint='Please select a different species or change the date range to include available data.'):
            self.block_config_bar_handling_updates = False
            self.block_MPL_canvas_updates = False
            return

        # get observations that have data for at least one of the selected species,
        # for the current resolution and matrix
        available_observations = get_networks_with_data(
            self.available_observation_data,
            self.selected_resolution,
            self.selected_matrix,
            self.selected_species,
        )

        # no observations are selected if the previous ones have no data for the new selection
        if not self.set_checkable_combobox_options(available_options=available_observations,
                                                   combobox_type='observations',
                                                   recovery_hint='Please select a different resolution or species, or change the date range to include available data.',
                                                   select_first_option=False):
            self.block_config_bar_handling_updates = False
            self.block_MPL_canvas_updates = False
            return
        
        # update buttons
        self.update_ghost_buttons("update_configuration_bar_fields")

        # update GHOST version field
        available_ghost_versions = self.available_ghost_versions
        if not self.set_combobox_options(available_options=available_ghost_versions, 
                                         combobox_type='ghost_version',
                                         recovery_hint='Please select a different GHOST version or change the date range to include available data.'):
            return

        # update GHOST features field
        available_ghost_features = self.available_ghost_features
        if not self.set_combobox_options(available_options=available_ghost_features, 
                                         combobox_type='ghost_features',
                                         recovery_hint='Please select a different GHOST features or change the date range to include available data.'):
            return

        # if no network is selected (after a date change), the user has to select one before reading
        if not self.selected_observations:
            self.no_data_to_read = True
            self.bu_read.setToolTip("Select a network to read data")
            self.disable_element(self.bu_read, "button")
            self.block_config_bar_handling_updates = False
            self.block_MPL_canvas_updates = False
            return

        # update selected networkspecies field
        self.selected_networkspecies = [
            f"{network}|{species}"
            for network in set(self.selected_observations)
            for species in set(self.selected_species)
            if network and species
        ]

        # only sync it with the menu selection before the first read has taken place
        # (afterwards it is updated in handle_data_selection_update)
        if self.first_read:
            self.networkspecies = copy.deepcopy(self.selected_networkspecies)

        # check if have filter species data
        for filter_networkspeci in copy.deepcopy(self.selected_filter_species).keys():
            filter_networkspeci_split = filter_networkspeci.split("|")
            filter_network = filter_networkspeci_split[0]
            filter_speci = filter_networkspeci_split[1]
            filter_matrix = self.parameter_dictionary[filter_speci]["matrix"]
            if filter_network not in available_observations:
                del self.selected_filter_species[filter_networkspeci]
                msg = f"Filter species {filter_networkspeci} is not available. Dropping it."
                show_message(self, msg)
                continue
            available_filter_matrices = sorted(
                self.available_observation_data[filter_network][
                    self.selected_resolution
                ]
            )
            if filter_matrix not in available_filter_matrices:
                del self.selected_filter_species[filter_networkspeci]
                msg = f"Filter species {filter_networkspeci} is not available. Dropping it."
                show_message(self, msg)
                continue
            available_filter_species = sorted(
                self.available_observation_data[filter_network][
                    self.selected_resolution
                ][filter_matrix]
            )
            if filter_speci not in available_filter_species:
                del self.selected_filter_species[filter_networkspeci]
                msg = f"Filter species {filter_networkspeci} is not available. Dropping it."
                show_message(self, msg)
                continue

        # update statistic mode field
        available_statistic_modes = [
            "Flattened",
            "Spatial|Temporal",
            "Temporal|Spatial",
        ]
        if not self.set_combobox_options(available_options=available_statistic_modes, 
                                         combobox_type='statistic_mode'):
            return

        # update statistic aggregation field
        if self.selected_statistic_mode == "Flattened":
            available_aggregation_statistics = []
        else:
            available_aggregation_statistics = [
                "Mean",
                "Median",
                "p1",
                "p5",
                "p10",
                "p25",
                "p75",
                "p90",
                "p95",
                "p99",
            ]
            if self.selected_statistic_aggregation == "":
                self.selected_statistic_aggregation = available_aggregation_statistics[
                    1
                ]
        self.cb_statistic_aggregation.addItems(available_aggregation_statistics)
        if self.selected_statistic_aggregation in available_aggregation_statistics:
            self.cb_statistic_aggregation.setCurrentText(
                self.selected_statistic_aggregation
            )
        else:
            if self.selected_statistic_mode == "Flattened":
                self.selected_statistic_aggregation = (
                    self.cb_statistic_aggregation.currentText()
                )
            elif self.from_conf:
                msg = f"Statistic aggregation {self.selected_statistic_aggregation} is not available."
                self.logger.error(msg)
                sys.exit(1)
            else:
                msg = f"Statistic aggregation {self.selected_statistic_aggregation} is not available. Choosing {self.cb_statistic_aggregation.currentText()} as it is the first option in the dropdown."
                show_message(self, msg)
                self.selected_statistic_aggregation = (
                    self.cb_statistic_aggregation.currentText()
                )

        # update statsummary periodic statistic aggregation field
        available_periodic_statistics = [
            "Mean",
            "Median",
            "p1",
            "p5",
            "p10",
            "p25",
            "p75",
            "p90",
            "p95",
            "p99",
        ]
        self.mpl_canvas.statsummary_periodic_aggregation.addItems(
            available_periodic_statistics
        )
        if (
            self.selected_periodic_statistic_aggregation
            in available_periodic_statistics
        ):
            self.mpl_canvas.statsummary_periodic_aggregation.setCurrentText(
                self.selected_periodic_statistic_aggregation
            )
        else:
            if self.from_conf:
                msg = f"Periodic statistic aggregation {self.selected_periodic_statistic_aggregation} is not available."
                self.logger.error(msg)
                sys.exit(1)
            else:
                msg = f"Periodic statistic aggregation {self.selected_periodic_statistic_aggregation} is not available. Choosing {self.mpl_canvas.statsummary_periodic_aggregation.currentText()} as it is the first option in the dropdown."
                show_message(self, msg)
                self.selected_periodic_statistic_aggregation = (
                    self.mpl_canvas.statsummary_periodic_aggregation.currentText()
                )

        # update statsummary periodic statistic mode field
        available_periodic_modes = ["Independent", "Cycle"]
        self.mpl_canvas.statsummary_periodic_mode.addItems(available_periodic_modes)
        if self.selected_periodic_statistic_mode in available_periodic_modes:
            self.mpl_canvas.statsummary_periodic_mode.setCurrentText(
                self.selected_periodic_statistic_mode
            )
        else:
            if self.from_conf:
                msg = f"Periodic statistic mode {self.selected_periodic_statistic_mode} is not available."
                self.logger.error(msg)
                sys.exit(1)
            else:
                msg = f"Periodic statistic mode {self.selected_periodic_statistic_mode} is not available. Choosing {self.mpl_canvas.statsummary_periodic_mode.currentText()} as it is the first option in the dropdown."
                show_message(self, msg)
                self.selected_periodic_statistic_mode = (
                    self.mpl_canvas.statsummary_periodic_mode.currentText()
                )

        # update timeseries statistic aggregation field
        available_timeseries_statistics = [
            "Mean",
            "Median",
            "p1",
            "p5",
            "p10",
            "p25",
            "p75",
            "p90",
            "p95",
            "p99",
        ]
        self.mpl_canvas.timeseries_stat.addItems(available_timeseries_statistics)
        if (
            self.selected_timeseries_statistic_aggregation
            in available_timeseries_statistics
        ):
            self.mpl_canvas.timeseries_stat.setCurrentText(
                self.selected_timeseries_statistic_aggregation
            )
        else:
            if self.from_conf:
                msg = f"Timeseries statistic aggregation {self.selected_timeseries_statistic_aggregation} is not available."
                self.logger.error(msg)
                sys.exit(1)
            else:
                msg = f"Timeseries statistic aggregation {self.selected_timeseries_statistic_aggregation} is not available. Choosing {self.mpl_canvas.timeseries_stat.currentText()} as it is the first option in the dropdown."
                show_message(self, msg)
                self.selected_timeseries_statistic_aggregation = (
                    self.mpl_canvas.timeseries_stat.currentText()
                )

        # update available models for selected fields
        get_valid_models(
            self,
            self.le_start_date.text(),
            self.le_end_date.text(),
            self.selected_resolution,
            self.selected_networkspecies,
        )

        # update models -- keeping previously selected models if available
        if self.config_bar_initialisation:
            for model_type in ['interpolated', 'gridded']:
                candidate_models = []
                for model in self.experiments:
                    # the conf carries the interpolation mode in the '::' tag,
                    # the menu rows are keyed by bare model id, so the tag is taken off here
                    model_id, _, conf_model_type = model.rpartition("::")
                    if not model_id:
                        model_id, conf_model_type = model, "interpolated"
                    if conf_model_type != model_type:
                        continue
                    if (model_id in self.models_menu["models"]["map_vars"]) and (
                        self.models_menu["models"]["enabled"][model_type].get(model_id, False)
                    ):
                        candidate_models.append(model_id)

                # only one gridded model can be plotted on the map at a time, keep first one
                if model_type == 'gridded':
                    if self.from_conf and len(candidate_models) > 1:
                        msg = ("It is not possible to load more than one gridded model from a configuration file. "
                               f"Selecting the first one: {candidate_models[0]}")
                        show_message(self, msg)
                    candidate_models = candidate_models[:1]
                self.models_menu["models"]["keep_selected"][model_type] = candidate_models

        for model_type in ['interpolated', 'gridded']:
            self.models_menu["models"]["keep_selected"][model_type] = [
                previous_selected_model
                for previous_selected_model in self.models_menu["models"]["keep_selected"][model_type]
                if (previous_selected_model in self.models_menu["models"]["map_vars"])
                and self.models_menu["models"]["enabled"][model_type].get(previous_selected_model, False)
            ]
        
        # update forecast menus
        self.update_models_menu()

        # update default qa
        # TODO: Have different selections of qa per species
        if any(self.selected_species):
            default_qa = get_default_qa(self, self.selected_species[0])
            previous_default_qa = copy.deepcopy(
                self.qa_menu["checkboxes"]["remove_default"]
            )
            self.qa_menu["checkboxes"]["remove_default"] = default_qa

            # update selected qa if previous selected qa was default (to new default)
            if set(self.qa_menu["checkboxes"]["remove_selected"]) == set(
                previous_default_qa
            ):
                self.qa_menu["checkboxes"]["remove_selected"] = default_qa

        # update layout fields
        self.update_layout_fields(self.mpl_canvas)

        self.no_data_to_read = False
        self.bu_read.setToolTip("Read selected configuration of data into memory")
        self.enable_element(self.bu_read, "button", {"color": "green"})

        # unset variable to allow interactive handling from now
        self.block_config_bar_handling_updates = False

        # unset variable to allow updating the canvas
        self.block_MPL_canvas_updates = False

    def update_layout_fields(self, canvas_instance):
        """
        Synchronise available plot types and layout selector options based on current data state.

        Parameters
        ----------
        canvas_instance : Canvas
            The Matplotlib canvas instance containing the layout options to be
            filtered and updated.
        """

        # set variable to block interactive handling while updating config bar parameters
        self.block_config_bar_handling_updates = True

        # remove plot types that need active temporal colocation and model
        if Version(matplotlib.__version__) < Version("3.8"):
            available_plots = [
                "scatter",
                "fairmode-target",
                "fairmode-statsummary",
                "contingencytable",
            ]
        else:
            available_plots = [
                "scatter",
                "taylor",
                "fairmode-target",
                "fairmode-statsummary",
                "contingencytable",
            ]
        for plot_type in available_plots:
            if (not self.temporal_colocation) or (
                (self.temporal_colocation) and (len(self.experiments) == 0)
            ):
                if plot_type in canvas_instance.layout_options:
                    canvas_instance.layout_options.remove(plot_type)
            else:
                if plot_type not in canvas_instance.layout_options:
                    canvas_instance.layout_options.append(plot_type)

            # remove fairmode plot types if do not have correct species / resolution
            speci = self.networkspeci.split("|")[1]
            if plot_type in ["fairmode-target", "fairmode-statsummary"]:
                if speci not in ["sconco3", "sconcno2", "pm10", "pm2p5"]:
                    if plot_type in canvas_instance.layout_options:
                        canvas_instance.layout_options.remove(plot_type)
                if (
                    speci in ["sconco3", "sconcno2"]
                    and self.active_resolution != "hourly"
                ) or (
                    speci in ["pm10", "pm2p5"]
                    and (self.active_resolution not in ["hourly", "daily"])
                ):
                    if plot_type in canvas_instance.layout_options:
                        canvas_instance.layout_options.remove(plot_type)

            # remove contingency table if do not have correct species / resolution
            elif plot_type == "contingencytable":
                if speci not in ["sconco3", "sconcno2", "pm10", "pm2p5", "sconcso2"]:
                    if plot_type in canvas_instance.layout_options:
                        canvas_instance.layout_options.remove(plot_type)
                if self.active_resolution != "hourly":
                    if plot_type in canvas_instance.layout_options:
                        canvas_instance.layout_options.remove(plot_type)

        # if there are no temporal resolutions (only yearly), skip periodic plots
        for plot_type in ["periodic", "periodic-violin"]:
            if self.active_resolution == "annual":
                if plot_type in canvas_instance.layout_options:
                    canvas_instance.layout_options.remove(plot_type)
            else:
                if plot_type not in canvas_instance.layout_options:
                    canvas_instance.layout_options.append(plot_type)

        # order alphabetically
        layout_options = sorted(canvas_instance.layout_options)

        # update position 2 in layout
        self.cb_position_2.clear()
        self.cb_position_2.addItems(layout_options)
        if self.position_2 in layout_options:
            self.cb_position_2.setCurrentText(self.position_2)
        else:
            self.block_config_bar_handling_updates = False
            self.cb_position_2.setCurrentText("None")
            self.block_config_bar_handling_updates = True

        # update position 3 in layout
        self.cb_position_3.clear()
        self.cb_position_3.addItems(layout_options)
        if self.position_3 in layout_options:
            self.cb_position_3.setCurrentText(self.position_3)
        else:
            self.block_config_bar_handling_updates = False
            self.cb_position_3.setCurrentText("None")
            self.block_config_bar_handling_updates = True

        # update position 4 in layout
        self.cb_position_4.clear()
        self.cb_position_4.addItems(layout_options)
        if self.position_4 in layout_options:
            self.cb_position_4.setCurrentText(self.position_4)
        else:
            self.block_config_bar_handling_updates = False
            self.cb_position_4.setCurrentText("None")
            self.block_config_bar_handling_updates = True

        # update position 5 in layout
        self.cb_position_5.clear()
        self.cb_position_5.addItems(layout_options)
        if self.position_5 in layout_options:
            self.cb_position_5.setCurrentText(self.position_5)
        else:
            self.block_config_bar_handling_updates = False
            self.cb_position_5.setCurrentText("None")
            self.block_config_bar_handling_updates = True

        # unset variable to allow interactive handling from now
        self.block_config_bar_handling_updates = False

    def update_models_menu(self):
        """
        Update internal models menu after checking if models have forecast options
        """

        # the conf leaves the interpolation mode tag off interpolated models
        # (e.g. 'mod-eu-000'), so normalise the keys to be able to look up the
        # aliases by the tagged raw data label used inside the dashboard
        read_models = {}
        for model, alias in self.experiments.items():
            model_id, _, conf_model_type = model.rpartition("::")
            if not model_id:
                model_id, conf_model_type = model, "interpolated"
            read_models["{}::{}".format(model_id, conf_model_type)] = alias

        # set all and selected models
        all_models = {}
        selected_models = {}

        for model_type in ['interpolated', 'gridded']:
            for mod in self.models_menu["models"]["map_vars"]:
                # skip model types the model has no data available in
                if not self.models_menu["models"]["enabled"][model_type].get(mod, False):
                    continue

                 # the raw data label carries the interpolation mode, so the same
                # experiment can be read interpolated and gridded at the same time
                data_label_raw = "{}::{}".format(mod, model_type)

                # keep the alias the model was last read under
                if data_label_raw in read_models:
                    data_label = read_models[data_label_raw]
                # keep the alias set in the .conf file
                elif data_label_raw in self.init_models:
                    data_label = self.init_models[data_label_raw]
                # no alias, mark gridded models
                elif model_type == "gridded":
                    data_label = "{} (gridded)".format(mod)
                # no alias, interpolated models keep the model name
                else:
                    data_label = mod

                all_models[data_label_raw] = data_label

                # model is checked in this mode?
                if mod in self.models_menu["models"]["keep_selected"][model_type]:
                    selected_models[data_label_raw] = data_label
        
        # if no obs are loaded (when MODEL is active), remove observations from labels
        if not self.obs_active:
            all_data_labels = list(all_models.values())
            all_data_labels_raw = list(all_models.keys())
            selected_data_labels = list(selected_models.values())
            selected_data_labels_raw = list(selected_models.keys())
        else:
            all_data_labels = [self.observations_data_label] + list(all_models.values())
            all_data_labels_raw = [self.observations_data_label] + list(all_models.keys())
            selected_data_labels = [self.observations_data_label] + list(
                selected_models.values()
            )
            selected_data_labels_raw = [self.observations_data_label] + list(
                selected_models.keys()
            )

        # save intial models if loading from .conf file to keep alias
        if self.from_conf:
            self.init_models = copy.deepcopy(selected_models)

        # check N available forecast days for model
        self.datareader.check_forecast(
            data_labels=all_data_labels,
            data_labels_raw=all_data_labels_raw,
            networkspecies=self.selected_networkspecies,
            resolution=self.selected_resolution,
            ghost_version=self.ghost_version,
        )

        # update forecast indices and data labels based on selected forecast data
        (
            selected_data_labels,
            selected_data_labels_raw,
            selected_models,
        ) = self.datareader.update_forecast_indices(
            data_labels=all_data_labels,
            data_labels_raw=all_data_labels_raw,
            selected_data_labels=selected_data_labels,
            selected_data_labels_raw=selected_data_labels_raw,
            networkspecies=self.selected_networkspecies,
            init=True,
            show_warnings=self.from_conf,
        )

        # if are loading from a .conf file then set data labels and models
        if self.from_conf:
            self.data_labels = copy.deepcopy(selected_data_labels)
            self.data_labels_raw = copy.deepcopy(selected_data_labels_raw)
            self.experiments = copy.deepcopy(selected_models)

    def enable_element(self, element, element_type, extra_arguments={}, prefix="menu"):
        """
        Make element active and update its formatting.

        Parameters
        ----------
        element : QtWidget (QtWidgets.QPushButton, QtWidgets.QComboBox)
            PyQt object
        element_type : str
            PyQt object type (button, combobox, etc.)
        extra_arguments : dict
            Extra arguments
        prefix : str
            Prefix of the format name in the stylesheet (menu, popup)
        
        Returns
        -------
        QtWidget (QtWidgets.QPushButton, QtWidgets.QComboBox)
            Updated PyQt object
        """

        element = set_formatting(element, self.formatting_dict[f"{prefix}_{element_type}"],
                                 extra_arguments=extra_arguments)
        element.setEnabled(True)

        return element
    
    def disable_element(self, element, element_type, prefix="menu"):
        """
        Make element inactive and update its formatting.

        Parameters
        ----------
        element : QtWidget (QtWidgets.QPushButton, QtWidgets.QComboBox)
            PyQt object
        element_type : str
            PyQt object type (button, combobox, etc.)
        prefix : str
            Prefix of the format name in the stylesheet (menu, popup)
        
        Returns
        -------
        QtWidget (QtWidgets.QPushButton, QtWidgets.QComboBox)
            Updated PyQt object
        """

        element = set_formatting(
            element,
            self.formatting_dict[f"{prefix}_{element_type}_disabled"],
            disabled=True,
        )
        element.setEnabled(False)

        return element
    
    def handle_switch_option_change(self, option_index):
        """
        Handle clicks on BOTH, OBS and MODEL

        Parameters
        ----------
        option_index : int
            Index of selected option in switch
        """

        option = self.switch.currentOption()
        
        if option in ["OBS", "BOTH"]:
            self.bu_QA = self.enable_element(self.bu_QA, "button")
            self.bu_flags = self.enable_element(self.bu_flags, "button")
            self.bu_multispecies = self.enable_element(self.bu_multispecies, "button")
            self.cb_ghost_features = self.enable_element(self.cb_ghost_features, "combobox")
            self.bu_rep = self.enable_element(self.bu_rep, "button")
            self.bu_period = self.enable_element(self.bu_period, "button")
            self.bu_meta = self.enable_element(self.bu_meta, "button")
        # option = "MODEL"
        else:
            self.bu_QA = self.disable_element(self.bu_QA, "button")
            self.bu_flags = self.disable_element(self.bu_flags, "button")
            self.bu_multispecies = self.disable_element(self.bu_multispecies, "button")
            self.cb_ghost_features = self.disable_element(self.cb_ghost_features, "combobox")
            self.bu_rep = self.disable_element(self.bu_rep, "button")
            self.bu_period = self.disable_element(self.bu_period, "button")
            self.bu_meta = self.disable_element(self.bu_meta, "button")

        if option in ["MODEL", "BOTH"]:
            # update available models for selected fields
            get_valid_models(
                self,
                self.le_start_date.text(),
                self.le_end_date.text(),
                self.selected_resolution,
                self.selected_networkspecies
            )
            # update forecast menus
            self.update_models_menu()
            self.bu_models = self.enable_element(self.bu_models, "button")
        # option = "OBS"
        else:
            # remove experiments from selected models if switching to OBS
            init_models(self)
            self.bu_models = self.disable_element(self.bu_models, "button")

    def handle_config_bar_params_change(self, changed_param):
        """
        Update internal state and synchronise interface fields when configuration parameters are modified.

        Parameters
        ----------
        changed_param : str
            The new value of the parameter that was modified in the
            configuration bar.
        """

        # if all the options of the observations, matrix or species menu are unticked, there is nothing to read
        if (changed_param == "") & (not self.block_config_bar_handling_updates):
            empty_menus = {
                self.cb_observations: "observations",
                self.cb_matrix: "matrix",
                self.cb_species: "species",
            }
            if self.sender() in empty_menus:
                # the selection is empty too, so that the next refresh of the menus keeps it empty
                setattr(self, f"selected_{empty_menus[self.sender()]}", [])
                self.no_data_to_read = True
                self.bu_read.setToolTip(f"Select {empty_menus[self.sender()]} to read data")
                self.disable_element(self.bu_read, "button")

        if (changed_param != "") & (not self.block_config_bar_handling_updates):
            # get event origin source
            event_source = self.sender()

            # the GHOST version has only changed for the event that changes it
            self.ghost_version_has_changed = False

            # if network, resolution, matrix, species, aggregation mode or resampling resolution have changed
            # then alter respective current selection for the changed param
            if event_source == self.cb_observations:
                new_selected_observations = self.cb_observations.currentData()
                # networks must be all GHOST or non-GHOST, otherwise keep previous selection
                if len({check_for_ghost(network) for network in new_selected_observations}) > 1:
                    msg = 'Networks must be all GHOST or non-GHOST. Keeping previous selection.'
                    show_message(self, msg)
                # actris/actris cannot be read with other networks, otherwise keep previous selection
                elif ("actris/actris" in new_selected_observations) and (len(new_selected_observations) > 1):
                    msg = 'actris/actris cannot be read with other networks. Keeping previous selection.'
                    show_message(self, msg)
                else:
                    self.selected_observations = new_selected_observations
                    # ensure that QA defaults have been updated if network has changed (i.e. to or from ACTRIS)
                    update_qa(self)
                    # default QA of the ticked networks, set here as the refresh of the menus
                    # below can stop early
                    self.provconf.parse_parameter("qa", None)
                    if self.selected_species:
                        self.qa_menu["checkboxes"]["remove_default"] = get_default_qa(self, self.selected_species[0])
                        self.qa_menu["checkboxes"]["remove_selected"] = self.qa_menu["checkboxes"]["remove_default"]

            elif event_source == self.cb_resolution:
                self.selected_resolution = changed_param

            elif event_source == self.cb_matrix:
                self.selected_matrix = self.cb_matrix.currentData()

            elif event_source == self.cb_species:
                self.selected_species = self.cb_species.currentData()

            elif event_source == self.cb_statistic_mode:
                self.selected_statistic_mode = changed_param

            elif event_source == self.cb_ghost_version:
                self.selected_ghost_version = changed_param

                # the GHOST standards of the new version (species, their fields, QA and flag
                # codes, GHOST networks), so that everything follows the menu
                self.ghost_version = self.selected_ghost_version
                self.provconf.parse_parameter("ghost_version", self.ghost_version)
                # its default QA (default_qa_standard, default_qa_non_negative), and the QA and
                # flag menus with its codes, starting again from its defaults (set here, as the
                # refresh of the menus below stops early when the version has no data)
                self.provconf.parse_parameter("qa", None)
                update_qa(self)
                update_flags(self)
                if self.selected_species:
                    self.qa_menu["checkboxes"]["remove_default"] = get_default_qa(self, self.selected_species[0])
                    self.qa_menu["checkboxes"]["remove_selected"] = self.qa_menu["checkboxes"]["remove_default"]

                generate_file_trees(self, ghost_version=self.selected_ghost_version, only_ghost=True)

                self.ghost_version_has_changed = True

            elif event_source == self.cb_ghost_features:
                self.selected_ghost_features = changed_param

            # set variable to check if date range changes
            self.date_range_has_changed = False

            # check if start date/end date have changed
            if (event_source == self.le_start_date) or (
                event_source == self.le_end_date
            ):
                self.date_range_has_changed = True

            # reinitalise multispecies tab if network, resolution, matrix or species change
            if event_source in [
                self.cb_observations,
                self.cb_resolution,
                self.cb_matrix,
                self.cb_species,
                self.cb_ghost_version
            ]:
                init_multispecies(self)

            # update configuration bar fields
            self.update_configuration_bar_fields()

    def handle_layout_update(self, changed_plot_type, sender=None):
        """
        Update the dashboard layout, axis elements, and widget visibility when a plot type changes.

        Parameters
        ----------
        changed_plot_type : str
            The name of the new plot type selected for a specific position.
        sender : int, optional
            The numerical identifier for the position (2-5) that triggered the
            update, if not determined by the event source. Defaults to None.
        """

        if (changed_plot_type != "") & (not self.block_config_bar_handling_updates):
            # get event origin source if not given
            if sender is not None:
                if sender == 2:
                    event_source = self.cb_position_2
                elif sender == 3:
                    event_source = self.cb_position_3
                elif sender == 4:
                    event_source = self.cb_position_4
                elif sender == 5:
                    event_source = self.cb_position_5
            else:
                event_source = self.sender()

            # update selected station plots, avoiding duplicates
            if event_source == self.cb_position_2:
                previous_plot_type = copy.deepcopy(self.position_2)
                self.position_2 = copy.deepcopy(changed_plot_type)
                changed_position = 2

            elif event_source == self.cb_position_3:
                previous_plot_type = copy.deepcopy(self.position_3)
                self.position_3 = copy.deepcopy(changed_plot_type)
                changed_position = 3

            elif event_source == self.cb_position_4:
                previous_plot_type = copy.deepcopy(self.position_4)
                self.position_4 = copy.deepcopy(changed_plot_type)
                changed_position = 4

            elif event_source == self.cb_position_5:
                previous_plot_type = copy.deepcopy(self.position_5)
                self.position_5 = copy.deepcopy(changed_plot_type)
                changed_position = 5

            # if changed plot type is selected elsewhere, then set that field to None
            if (changed_plot_type == self.position_2) & (
                event_source != self.cb_position_2
            ):
                self.position_2 = "None"

            elif (changed_plot_type == self.position_3) & (
                event_source != self.cb_position_3
            ):
                self.position_3 = "None"

            if (changed_plot_type == self.position_4) & (
                event_source != self.cb_position_4
            ):
                self.position_4 = "None"

            elif (changed_plot_type == self.position_5) & (
                event_source != self.cb_position_5
            ):
                self.position_5 = "None"

            # remove axis elements for previous plot type, and from dashboard_plots
            if (previous_plot_type in self.dashboard_plots) & (
                previous_plot_type in self.mpl_canvas.plot_axes
            ):
                ax = self.mpl_canvas.plot_axes[previous_plot_type]
                self.mpl_canvas.plotting.remove_axis_elements(ax, previous_plot_type)
                if isinstance(ax, dict):
                    for sub_ax in ax.values():
                        sub_ax.remove()
                elif isinstance(ax, list):
                    for sub_ax in ax:
                        sub_ax.remove()
                else:
                    ax.remove()

                # hide qt elements for previous plot type
                for menu_button, save_button, save_data_button, element in zip(
                    self.mpl_canvas.menu_buttons,
                    self.mpl_canvas.save_buttons,
                    self.mpl_canvas.save_data_buttons,
                    self.mpl_canvas.elements,
                ):
                    menu_plot_type = menu_button.objectName().split("_menu")[0]
                    menu_plot_type = correct_plot_type_name(menu_plot_type)

                    if previous_plot_type == menu_plot_type:
                        menu_button.hide()
                        save_button.hide()
                        save_data_button.hide()
                        previous_plot_type = correct_plot_type_name(previous_plot_type)
                        # closed rather than only hidden, so the menu is not
                        # still taken to be open the next time the plot is
                        # chosen, when its settings button would need two
                        # clicks to open it
                        self.mpl_canvas.close_settings_menus([previous_plot_type])
                        break

            # if changed_plot_type already axis on another axis then remove those axis elements
            if (changed_plot_type in self.dashboard_plots) & (
                changed_plot_type in self.mpl_canvas.plot_axes
            ):
                ax = self.mpl_canvas.plot_axes[changed_plot_type]
                self.mpl_canvas.plotting.remove_axis_elements(ax, changed_plot_type)
                if isinstance(ax, dict):
                    for sub_ax in ax.values():
                        sub_ax.remove()
                elif isinstance(ax, list):
                    for sub_ax in ax:
                        sub_ax.remove()
                else:
                    ax.remove()
                self.dashboard_plots[
                    self.dashboard_plots.index(changed_plot_type)
                ] = "None"

            # update active dashboard plots
            del self.dashboard_plots[changed_position - 2]
            self.dashboard_plots.insert(changed_position - 2, changed_plot_type)

            # update plot axis for new plot type
            self.update_plot_axis(self.mpl_canvas, event_source, changed_plot_type)

            # update plot if changed_plot_type != 'None'
            if changed_plot_type != "None":
                # format axis
                format_axis(
                    self,
                    self.mpl_canvas,
                    self.mpl_canvas.plot_axes[changed_plot_type],
                    changed_plot_type,
                    self.mpl_canvas.plot_characteristics[changed_plot_type],
                    map_extent=self.map_extent,
                )

                # make plot
                self.mpl_canvas.update_associated_active_dashboard_plot(
                    changed_plot_type, switch_networkspeci=True
                )

                # update qt elements geometry for changed plot type
                self.update_qt_elements_geometry(
                    plot_types=[changed_plot_type], positions=[changed_position]
                )

            # update layout fields
            self.update_layout_fields(self.mpl_canvas)

            # draw changes
            self.mpl_canvas.figure.canvas.draw_idle()

        return None

    def update_plot_axis(self, canvas_instance, changed_position, changed_plot_type):
        """
        Update the Matplotlib subplot axes based on the selected layout position and plot type.

        Parameters
        ----------
        canvas_instance : Canvas
            The Matplotlib canvas instance where the subplots will be generated.
        changed_position : QComboBox or int
            The widget or numerical identifier indicating the dashboard position to update.
        changed_plot_type : str
            The identifier of the plot type determining the subplot geometry and class.
        """

        # since we have no data, we need to use a random reference to initialize the polar axes
        # the axis will be updated when we create the taylor diagram
        if changed_plot_type == "taylor":
            reference_stddev = 7.5
            plot_characteristics = canvas_instance.plot_characteristics["taylor"]
            ghelper = canvas_instance.plotting.taylor.get_grid_helper(reference_stddev, plot_characteristics)
        elif changed_plot_type == "fairmode-statsummary":
            # get number of rows and columns
            ncols = 4
            nrows = 8 if any(species in ["sconco3", "sconcno2", "pm10"] for species in self.species) else 7

        # position 2 (top right)
        if changed_position == self.cb_position_2 or changed_position == 2:
            if changed_plot_type in ["periodic", "periodic-violin"]:
                canvas_instance.plot_axes[changed_plot_type] = {}
                canvas_instance.plot_axes[changed_plot_type][
                    "hour"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (15, 53), rowspan=15, colspan=49
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "dayofweek"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (34, 83), rowspan=15, colspan=19
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "month"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (34, 53), rowspan=15, colspan=28
                    )
                )
            elif changed_plot_type == "taylor":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (9, 65), rowspan=36, colspan=18
                    ),
                    axes_class=fa.FloatingAxes,
                    grid_helper=ghelper,
                )
            elif changed_plot_type in ["statsummary", "metadata"]:
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (15, 50), rowspan=36, colspan=50
                    )
                )
            elif changed_plot_type == "fairmode-statsummary":
                inner_gs = canvas_instance.gridspec.new_subplotspec(
                    (14, 63), rowspan=36, colspan=36
                ).subgridspec(
                    nrows,
                    ncols,
                    **canvas_instance.plot_characteristics["fairmode-statsummary"][
                        "gridspec_kw"
                    ],
                )
            elif changed_plot_type != "None":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (15, 53), rowspan=34, colspan=51
                    )
                )

        # position 3 (bottom left)
        if changed_position == self.cb_position_3 or changed_position == 3:
            if changed_plot_type in ["periodic", "periodic-violin"]:
                canvas_instance.plot_axes[changed_plot_type] = {}
                canvas_instance.plot_axes[changed_plot_type][
                    "hour"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 4), rowspan=18, colspan=28
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "dayofweek"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 22), rowspan=18, colspan=10
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "month"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 4), rowspan=18, colspan=17
                    )
                )
            elif changed_plot_type == "taylor":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 5), rowspan=38, colspan=18
                    ),
                    axes_class=fa.FloatingAxes,
                    grid_helper=ghelper,
                )
            elif changed_plot_type in ["statsummary", "metadata"]:
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 1), rowspan=38, colspan=28
                    )
                )
            elif changed_plot_type == "fairmode-statsummary":
                inner_gs = canvas_instance.gridspec.new_subplotspec(
                    (61, 8), rowspan=38, colspan=24
                ).subgridspec(
                    nrows,
                    ncols,
                    **canvas_instance.plot_characteristics["fairmode-statsummary"][
                        "gridspec_kw"
                    ],
                )
            elif changed_plot_type != "None":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 4), rowspan=38, colspan=28
                    )
                )

        # position 4 (bottom centre)
        if changed_position == self.cb_position_4 or changed_position == 4:
            if changed_plot_type in ["periodic", "periodic-violin"]:
                canvas_instance.plot_axes[changed_plot_type] = {}
                canvas_instance.plot_axes[changed_plot_type][
                    "hour"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 38), rowspan=18, colspan=28
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "dayofweek"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 56), rowspan=18, colspan=10
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "month"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 38), rowspan=18, colspan=17
                    )
                )
            elif changed_plot_type == "taylor":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 40), rowspan=38, colspan=18
                    ),
                    axes_class=fa.FloatingAxes,
                    grid_helper=ghelper,
                )
            elif changed_plot_type in ["statsummary", "metadata"]:
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 35), rowspan=38, colspan=28
                    )
                )
            elif changed_plot_type == "fairmode-statsummary":
                inner_gs = canvas_instance.gridspec.new_subplotspec(
                    (61, 41), rowspan=38, colspan=25
                ).subgridspec(
                    nrows,
                    ncols,
                    **canvas_instance.plot_characteristics["fairmode-statsummary"][
                        "gridspec_kw"
                    ],
                )
            elif changed_plot_type != "None":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 38), rowspan=38, colspan=28
                    )
                )

        # position 5 (bottom right)
        if changed_position == self.cb_position_5 or changed_position == 5:
            if changed_plot_type in ["periodic", "periodic-violin"]:
                canvas_instance.plot_axes[changed_plot_type] = {}
                canvas_instance.plot_axes[changed_plot_type][
                    "hour"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 72), rowspan=18, colspan=28
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "dayofweek"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 90), rowspan=18, colspan=10
                    )
                )
                canvas_instance.plot_axes[changed_plot_type][
                    "month"
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (82, 72), rowspan=18, colspan=17
                    )
                )
            elif changed_plot_type == "taylor":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 72), rowspan=38, colspan=18
                    ),
                    axes_class=fa.FloatingAxes,
                    grid_helper=ghelper,
                )
            elif changed_plot_type in ["statsummary", "metadata"]:
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 69), rowspan=38, colspan=28
                    )
                )
            elif changed_plot_type == "fairmode-statsummary":
                inner_gs = canvas_instance.gridspec.new_subplotspec(
                    (61, 75), rowspan=38, colspan=25
                ).subgridspec(
                    nrows,
                    ncols,
                    **canvas_instance.plot_characteristics["fairmode-statsummary"][
                        "gridspec_kw"
                    ],
                )
            elif changed_plot_type != "None":
                canvas_instance.plot_axes[
                    changed_plot_type
                ] = canvas_instance.figure.add_subplot(
                    canvas_instance.gridspec.new_subplotspec(
                        (60, 72), rowspan=38, colspan=28
                    )
                )

        # initialise polar axis for Taylor plots
        if changed_plot_type == "taylor":
            canvas_instance.plotting.taylor_polar_relevant_axis = (
                canvas_instance.plot_axes[changed_plot_type].get_aux_axes(
                    PolarAxes.PolarTransform()
                )
            )

            # Taylor diagrams use a curvilinear grid whose tick positions
            # come from a fixed ExtremeFinder set when the diagram is built
            # (see make_taylor()), not from xlim/ylim - so the toolbar's
            # set_xlim()/set_ylim() leaves the grid's cached extent stale and
            # the ticks vanish. The diagram is a fixed comparison space
            # anyway, not a literal data range, so zoom/pan is disabled
            # through the hook matplotlib's toolbar checks
            disable_axis_navigation(
                [
                    canvas_instance.plot_axes[changed_plot_type],
                    canvas_instance.plotting.taylor_polar_relevant_axis,
                ]
            )

        elif changed_plot_type == "fairmode-statsummary":
            # create gridspec and add it to a list
            canvas_instance.plot_axes[changed_plot_type] = [
                canvas_instance.figure.add_subplot(inner_gs[i, j])
                for i in range(nrows)
                for j in range(ncols)
            ]

        # save space given to heatmap in this position, the axis is fitted inside it
        # each time the heatmap is made, as its labels and colourbar change (see make_heatmap())
        if changed_plot_type == "heatmap":
            canvas_instance.heatmap_slot = canvas_instance.plot_axes[
                changed_plot_type
            ].get_position()
            if changed_position == self.cb_position_2 or changed_position == 2:
                canvas_instance.heatmap_scale = 0.8
            else:
                canvas_instance.heatmap_scale = 1.0
                
        # done once the axes exist, whichever of the branches above made them
        if changed_plot_type in NON_NAVIGABLE_PLOTS:
            if changed_plot_type in canvas_instance.plot_axes:
                disable_axis_navigation(canvas_instance.plot_axes[changed_plot_type])

    def get_forecast_selections(self):
        """
        Get the forecast options and days selected in the models menu for each selected
        model with forecast data (gridded models loaded interpolated follow their interpolated ones).

        Returns
        -------
        forecast_selections : dict
            Selected forecast options and days per model, e.g. {'a59g-regional-000': (('day',), ('2', '4'))},
            with days set to 'all' when no days or all days are selected
        """

        forecast_selections = {}
        selected_models = self.models_menu["models"]["keep_selected"]
        for model_type in ["interpolated", "gridded"]:
            for mod in selected_models[model_type]:
                # gridded models loaded interpolated follow the forecast options of their interpolated versions
                if (model_type == "gridded") and (mod in selected_models["interpolated"]):
                    continue

                # get the data label the forecast options of the model are stored under
                # (the alias set in the .conf file when there is one)
                model = "{}::{}".format(mod, model_type)
                if model not in self.models_menu["models"]["forecast"]:
                    if model in self.init_models:
                        model = self.init_models[model]
                    elif model_type == "gridded":
                        model = "{} (gridded)".format(mod)
                    else:
                        model = mod
                if model not in self.models_menu["models"]["forecast"]:
                    continue

                # skip models without forecast data, as forecast options do not apply to them
                available_forecast_days = self.models_menu["models"]["forecast_days"][model][0]
                if len(available_forecast_days) == 0:
                    continue

                # get selected forecast options and days, taking all days if none or all are selected
                selected_forecast_options = tuple(sorted(self.models_menu["models"]["forecast"][model][1]))
                selected_forecast_days = tuple(sorted(
                    (day.split("day")[-1].strip()
                     for day in self.models_menu["models"]["forecast_days"][model][1]),
                    key=int,
                ))
                if len(selected_forecast_days) in [0, len(available_forecast_days)]:
                    selected_forecast_days = "all"

                forecast_selections[model] = (selected_forecast_options, selected_forecast_days)

        return forecast_selections

    def handle_data_selection_update(self):
        """Execute the data reading process and synchronise the interface and canvas based on current selections."""

        # check start and end dates are valid before reading
        start_date = QtCore.QDate.fromString(self.le_start_date.text(), "yyyyMMdd")
        end_date = QtCore.QDate.fromString(self.le_end_date.text(), "yyyyMMdd")
        invalid_dates = [
            f"{date_name} ('{line_edit.text()}')"
            for date_name, line_edit, date in [
                ("start date", self.le_start_date, start_date),
                ("end date", self.le_end_date, end_date),
            ]
            if not date.isValid()
        ]
        if invalid_dates:
            msg = f"Invalid {' and '.join(invalid_dates)}. Dates must be given as YYYY-MM-DD. Data won't be read."
            show_message(self, msg)
            return
        if start_date >= end_date:
            msg = "End date must be after start date. Data won't be read."
            show_message(self, msg)
            return

        # if have no data to read, then do not read any data
        if self.no_data_to_read:
            return

        # GHOST observations can only be read for the species of the selected GHOST version:
        # if none is in it, nothing is read, otherwise the others are not read
        if self.selected_observations and all(check_for_ghost(network) for network in self.selected_observations):
            missing_species = [
                speci for speci in self.selected_species if speci not in self.ghost_parameter_dictionary
            ]
            if missing_species:
                is_are = 'is' if len(missing_species) == 1 else 'are'
                if len(missing_species) == len(self.selected_species):
                    msg = (f"Species {', '.join(missing_species)} {is_are} not in GHOST version "
                           f"{self.selected_ghost_version}. Please select a different GHOST version.")
                    show_message(self, msg)
                    return
                msg = (f"Species {', '.join(missing_species)} {is_are} not in GHOST version "
                       f"{self.selected_ghost_version}, it will not be read.")
                show_message(self, msg)
                # untick them in the species menu, without refreshing the menus
                self.block_config_bar_handling_updates = True
                for row in range(self.cb_species.model().rowCount()):
                    item = self.cb_species.model().item(row)
                    if item.text() in missing_species:
                        item.setCheckState(QtCore.Qt.Unchecked)
                self.block_config_bar_handling_updates = False
                self.selected_species = [
                    speci for speci in self.selected_species if speci not in missing_species
                ]

        # forecast options are applied to all models, so do not read if models with
        # forecast data have different forecast options or days selected
        if not self.from_conf:
            forecast_selections = self.get_forecast_selections()
            if len(set(forecast_selections.values())) > 1:
                selections_str = ", ".join(
                    "{}: {}".format(
                        model,
                        "none" if not options else "{} ({})".format(
                            "/".join(options), "all days" if days == "all"
                            else "day{} {}".format("s" if len(days) > 1 else "", ", ".join(days))
                        ),
                    )
                    for model, (options, days) in forecast_selections.items()
                )
                msg = ("Models with forecast data must have the same forecast option and days "
                       f"selected, as they are applied to all models ({selections_str}). "
                       "Data won't be read.")
                show_message(self, msg)
                return

        # update mouse cursor to a waiting cursor
        self.busy_cursor.set("handle_data_selection_update")

        # clear previously selected relative/absolute station indices
        self.mpl_canvas.relative_selected_station_inds = np.array([], dtype=np.int32)
        self.mpl_canvas.absolute_selected_station_inds = np.array([], dtype=np.int32)
        self.mpl_canvas.absolute_non_selected_station_inds = np.array(
            [], dtype=np.int32
        )

        # set variable that blocks updating of MPL canvas until all data has been updated
        self.block_MPL_canvas_updates = True
        self.performing_read = True

        # set previous active variables
        self.previous_start_date = self.start_date
        self.previous_end_date = self.end_date
        self.previous_network = self.network
        self.previous_resolution = self.resolution
        self.previous_species = self.species
        self.previous_qa = self.qa
        self.previous_flags = self.flags
        self.previous_filter_species = self.filter_species
        self.mpl_canvas.previous_plot_options = copy.deepcopy(
            self.mpl_canvas.current_plot_options
        )
        self.previous_ghost_features = self.ghost_features
        self.previous_obs_active = self.obs_active

        # if previous data labels contain daily or combined forecast data, then ensure data labels, models and plotting params
        # refer to the data labels per day, not the summary label
        if (
            (
                np.any(
                    [True for data_label in self.data_labels if "-daily" in data_label]
                )
            )
            or (
                np.any(
                    [
                        True
                        for data_label in self.data_labels
                        if "-combined" in data_label
                    ]
                )
            )
        ) & (not self.from_conf):
            self.previous_models_summary = self.experiments
            self.previous_data_labels_summary = self.data_labels
            self.previous_data_labels_raw_summary = self.data_labels_raw
            self.plotting_params_summary = copy.deepcopy(self.plotting_params)
            self.previous_models = self.original_models
            self.previous_data_labels = self.original_data_labels
            self.previous_data_labels_raw = self.original_data_labels_raw
            self.plotting_params = self.original_plotting_params
        else:
            self.previous_models = self.experiments
            self.previous_data_labels = self.data_labels
            self.previous_data_labels_raw = self.data_labels_raw

        # set new active variables as selected variables from menu
        self.start_date = int(self.le_start_date.text())
        self.end_date = int(self.le_end_date.text())
        self.network = self.selected_observations
        self.resolution = self.selected_resolution
        self.resampling_resolution = self.cb_resampling_resolution.currentText()
        # set active resolution, resampling_resolution when set, otherwise resolution
        if self.resampling_resolution != "None":
            self.active_resolution = self.resampling_resolution
        else:
            self.active_resolution = self.resolution
        self.species = self.selected_species
        self.qa = copy.deepcopy(self.qa_menu["checkboxes"]["remove_selected"])
        for speci in self.species:
            self.qa_per_species[speci] = copy.deepcopy(self.qa)
        self.flags = copy.deepcopy(self.flag_menu["checkboxes"]["remove_selected"])
        self.networkspecies = [
            f"{network}|{species}"
            for network in set(self.network)
            for species in set(self.species)
            if network and species
        ]
        self.obs_active = True if self.switch.currentOption() in ['OBS', 'BOTH'] else False

        self.networkspeci = self.networkspecies[0]
        self.filter_species = copy.deepcopy(self.selected_filter_species)
        self.ghost_version = self.selected_ghost_version
        self.ghost_features = self.selected_ghost_features

        # if are not loading from conf then get data labels, models and forecast indices
        if not self.from_conf:
            # only one gridded model can be plotted on the map at a time, keep first one
            selected_gridded_models = self.models_menu["models"]["keep_selected"]["gridded"]
            if len(selected_gridded_models) > 1:
                msg = ("It is not possible to plot more than one gridded model. "
                       f"Selecting the first one: {selected_gridded_models[0]}")
                show_message(self, msg)
                self.models_menu["models"]["keep_selected"]["gridded"] = selected_gridded_models[:1]

            # get the models selected on the models menu, interpolated and gridded
            models = {}
            for mod in self.models_menu["models"]["map_vars"]:
                for model_type in ['interpolated', 'gridded']:
                    if mod not in self.models_menu["models"]["keep_selected"][model_type]:
                        continue
                    # the raw data label carries the interpolation mode, so the same
                    # experiment can be read interpolated and gridded at the same time
                    data_label_raw = "{}::{}".format(mod, model_type)

                    # keep the alias the model was last read under
                    if data_label_raw in self.previous_models:
                        models[data_label_raw] = self.previous_models[data_label_raw]
                    # keep the alias set in the .conf file
                    elif data_label_raw in self.init_models:
                        models[data_label_raw] = self.init_models[data_label_raw]
                    # no alias, mark gridded models
                    elif model_type == "gridded":
                        models[data_label_raw] = "{} (gridded)".format(mod)
                    # no alias, interpolated models keep the model name
                    else:
                        models[data_label_raw] = mod
            
            # if no obs are loaded (when MODEL is active), remove observations from labels
            if not self.obs_active:
                data_labels = list(models.values())
                data_labels_raw = list(models.keys())
            else:
                data_labels = [self.observations_data_label] + list(models.values())
                data_labels_raw = [self.observations_data_label] + list(models.keys())
            self.forecast = []

            # models selected interpolated, as their gridded versions follow their forecast options
            interpolated_model_ids = {
                get_model_id(model_raw)
                for model_raw in models
                if not model_raw.endswith("::gridded")
            }

            for model_raw, model in models.items():
                # skip gridded models loaded interpolated, as they follow the forecast
                # options of their interpolated versions
                if model_raw.endswith("::gridded") and (
                    get_model_id(model_raw) in interpolated_model_ids
                ):
                    continue

                # skip models without forecast options in the menu (no data in the period)
                if model not in self.models_menu["models"]["forecast"]:
                    continue

                # get available and selected forecast options
                selected_forecast_options = self.models_menu["models"]["forecast"][
                    model
                ][1]
                available_forecast_days = [
                    day.split("day")[-1].strip()
                    for day in self.models_menu["models"]["forecast_days"][model][0]
                ]
                selected_forecast_days = [
                    day.split("day")[-1].strip()
                    for day in self.models_menu["models"]["forecast_days"][model][1]
                ]
                # set boolean if no forecast days are selected then by default take all
                if len(selected_forecast_days) == 0:
                    take_all_forecast_days = True
                else:
                    take_all_forecast_days = False

                # otherwise modify model to combine with forecast option
                if len(selected_forecast_options) > 0:
                    # iterate through selected forecast options for model
                    for selected_forecast_option in selected_forecast_options:
                        # zip through available forecast indices and days for model
                        for forecast_day in available_forecast_days:
                            # if the forecast day has been selected or want to take all forecast day, the proceed
                            if (forecast_day in selected_forecast_days) or (
                                take_all_forecast_days
                            ):
                                # are taking all forecast days, if so do not attach day to forecast var
                                if (take_all_forecast_days) or (
                                    len(selected_forecast_days)
                                    == self.forecast_days_per_data_label[
                                        self.networkspeci
                                    ][model]
                                ):
                                    forecast_var = "{}".format(selected_forecast_option)
                                # otherwise attach forecast day
                                else:
                                    forecast_var = "{}{}".format(
                                        selected_forecast_option, forecast_day
                                    )
                                if forecast_var not in self.forecast:
                                    self.forecast.append(forecast_var)

            # update forecast indices and data labels based on selected forecast data
            (
                self.data_labels,
                self.data_labels_raw,
                self.experiments,
            ) = self.datareader.update_forecast_indices(
                data_labels=data_labels,
                data_labels_raw=data_labels_raw,
                networkspecies=self.networkspecies,
                show_warnings=True,
            )

        # remove bias plot options if have no models loaded
        if len(self.data_labels) == 1:
            for plot_type in self.mpl_canvas.all_plots:
                if "bias" in self.mpl_canvas.current_plot_options[plot_type]:
                    self.mpl_canvas.current_plot_options[plot_type].remove("bias")
                    update_plot_options(self.mpl_canvas, plot_type)
                    if plot_type == "statsummary":
                        self.block_config_bar_handling_updates = True
                        self.mpl_canvas.check_statsummary_stats()
                        self.block_config_bar_handling_updates = False

        # if spatial_colocation is not active, force filter_species to be empty dict if it is not already
        # inform user of this
        if (self.filter_species) and (not self.spatial_colocation):
            self.filter_species = {}
            msg = '"spatial_colocation" must be set to True if wanting to use "filter_species" option.'
            show_message(self, msg)

        # set read operations to be empty list initially
        read_operations = []

        # if first read then need to read all data
        if self.first_read:
            read_operations = ["reset"]

        # determine if any of the key variables have changed
        # (network, resolution, species, qa, flags, filter_species, ghost_features)
        # if any have changed, observations and any selected models have to be re-read entirely
        elif (
            (self.network != self.previous_network)
            or (self.resolution != self.previous_resolution)
            or (self.species != self.previous_species)
            or (self.ghost_features != self.previous_ghost_features)
            or (self.obs_active != self.previous_obs_active)
            or (not np.array_equal(self.qa, self.previous_qa))
            or (not np.array_equal(self.flags, self.previous_flags))
            or (
                str(dict(sorted(self.filter_species.items())))
                != str(dict(sorted(self.previous_filter_species.items())))
            )
            or (
                str(dict(sorted(self.calibration_factor.items())))
                != str(dict(sorted(self.previous_calibration_factor.items())))
            )
        ):
            read_operations = ["reset"]

        # key variables have not changed, has start/end date?
        else:
            # determine if start date/end date have changed
            if (self.start_date != self.previous_start_date) or (
                self.end_date != self.previous_end_date
            ):
                # if date range has changed then determine type of overlap with previous date range
                # no overlap (i.e. start date >= than previous end date, or end date <= than previous start date)?
                if (self.start_date >= self.previous_end_date) or (
                    self.end_date <= self.previous_start_date
                ):
                    read_operations = ["reset"]
                # data range fully inside previous data range (i.e. start date later and end date earlier)?
                elif (self.start_date > self.previous_start_date) & (
                    self.end_date < self.previous_end_date
                ):
                    read_operations = ["cut_left", "cut_right"]
                # need to read data on left edge and right edge of previous date range
                # (i.e. start date earlier and end date later)?
                elif (self.start_date < self.previous_start_date) & (
                    self.end_date > self.previous_end_date
                ):
                    read_operations = ["read_left", "read_right"]
                # need to read data on left edge and cut on right edge of previous date range
                # (i.e. start date earlier and end date earlier)?
                elif (self.start_date < self.previous_start_date) & (
                    self.end_date < self.previous_end_date
                ):
                    read_operations = ["read_left", "cut_right"]
                # need to cut data on left edge and read data on right edge of previous date range
                # (i.e. start date later and end date later)?
                elif (self.start_date > self.previous_start_date) & (
                    self.end_date > self.previous_end_date
                ):
                    read_operations = ["cut_left", "read_right"]
                # need to read data on left edge of previous date range (i.e. start date earlier)?
                elif self.start_date < self.previous_start_date:
                    read_operations = ["read_left"]
                # need to read data on right edge of previous date range (i.e. end date later)?
                elif self.end_date > self.previous_end_date:
                    read_operations = ["read_right"]
                # need to cut data on left edge of previous date range (i.e. start date later)?
                elif self.start_date > self.previous_start_date:
                    read_operations = ["cut_left"]
                # need to cut data on right edge of previous date range (i.e. end date earlier)?
                elif self.end_date < self.previous_end_date:
                    read_operations = ["cut_right"]

        # determine if any models need removing or reading
        models_to_remove = [
            model
            for model in self.previous_models.values()
            if model not in list(self.experiments.values())
        ]
        models_to_read = [
            model
            for model in self.experiments.values()
            if model not in list(self.previous_models.values())
        ]
        if "reset" not in read_operations:
            if len(models_to_remove) > 0:
                read_operations.append("remove_mod")
            if len(models_to_read) > 0:
                read_operations.append("read_mod")

        # have no read operations?
        if len(read_operations) == 0:
            # if have daily or combined forecast active and have no read operations,
            # then revert data labels, models and plotting params to how they were before as will not entering filter
            if (
                (
                    np.any(
                        [
                            True
                            for data_label in self.data_labels
                            if "-daily" in data_label
                        ]
                    )
                )
                or (
                    np.any(
                        [
                            True
                            for data_label in self.data_labels
                            if "-combined" in data_label
                        ]
                    )
                )
            ) & (not self.from_conf):
                self.experiments = self.previous_models_summary
                self.data_labels = self.previous_data_labels_summary
                self.data_labels_raw = self.previous_data_labels_raw_summary
                self.plotting_params = self.plotting_params_summary

        # have read operations?
        elif len(read_operations) > 0:
            # if reading/cutting observations then cover canvas to do updates gracefully
            if (
                ("reset" in read_operations)
                or ("cut_left" in read_operations)
                or ("cut_right" in read_operations)
                or ("read_left" in read_operations)
                or ("read_right" in read_operations)
            ):
                # the plots' settings menus are closed too, as they would
                # otherwise be left open over plots no longer drawn
                self.mpl_canvas.close_settings_menus()
                self.mpl_canvas.canvas_cover.show()
            # otherwise, just cover plotting axes as are adding/removing models
            else:
                self.mpl_canvas.cover_plot_axes()
            # update to show covers immediately - repaint() rather than
            # flush_events(), which would also deliver queued user input
            # mid-handler (see update_map_station_selection())
            self.mpl_canvas.figure.canvas.draw_idle()
            self.mpl_canvas.figure.canvas.repaint()

            # clear all axes elements
            for plot_type, ax in self.mpl_canvas.plot_axes.items():
                self.mpl_canvas.plotting.remove_axis_elements(ax, plot_type)

            # set current time array, as previous time array
            self.previous_time_array = self.time_array

            # set current station references, as previous station references
            self.previous_station_references = self.station_references

            # set current relevant yearmonths, as previous relevant yearmonths
            self.previous_yearmonths = self.yearmonths

            # read data
            self.datareader.read_setup(
                read_operations,
                models_to_remove=models_to_remove,
                models_to_read=models_to_read,
            )

            # restore mouse cursor to normal if have no valid data after read
            if self.invalid_read:
                self.busy_cursor.unset("handle_data_selection_update")
                return

            # the active map networkspeci may have just been dropped (0 stations for it)
            if self.networkspeci not in self.networkspecies:
               self.networkspeci = self.networkspecies[0]

            # if species has changed, or first read, update species specific lower/upper limits
            if (self.first_read) or (self.species != self.previous_species):
                # on first read set bounds on boxes, but do not update from parameter_dictionary again 
                # they might have been updated in a configuration file
                if self.species != self.previous_species:
                    # get default GHOST limits
                    # TODO: Set bounds per species
                    self.lower_bound[self.species[0]] = np.float32(
                        self.parameter_dictionary[self.species[0]]["extreme_lower_limit"]
                    )
                    self.upper_bound[self.species[0]] = np.float32(
                        self.parameter_dictionary[self.species[0]]["extreme_upper_limit"]
                    )
                self.le_minimum_value.setText(str(self.lower_bound[self.species[0]]))
                self.le_maximum_value.setText(str(self.upper_bound[self.species[0]]))

            # update available resampling statistics
            self.mpl_canvas.update_resampling_statistics()

            # run function to update filter
            self.mpl_canvas.handle_data_filter_update()

            # for non-GHOST, we call update_metadata_fields after filtering to remove the stations that have
            # 0 valid measurements, to do this we need to have valid_station_inds, which is obtained
            # after filtering
            if not self.reading_ghost:
                if self.station_cap:
                    update_metadata_fields(self, cap=True)
                else:
                    update_metadata_fields(self)

            # generate list of sorted z1/z2 data arrays names in memory, putting observations
            # before models if they are loaded, and empty string item as first element in z2 array list
            # (for changing from 'difference' statistics to 'absolute')
            # do not include gridded data labels as options, as they have no station data
            # (the lead days drawn on the grid are chosen in the grid lead days combobox)
            raw_per_data_label = dict(zip(self.data_labels, self.data_labels_raw))
            label_options = [
                label
                for label in self.data_labels
                if not raw_per_data_label[label].endswith("::gridded")
            ]
            if self.observations_data_label in label_options:
                label_options.remove(self.observations_data_label)
                label_options.insert(0, self.observations_data_label)
            self.z1_arrays = np.array(label_options)
            self.z2_arrays = np.append([""], label_options)

            # fill grid lead days with the lead days read for the gridded model,
            # checking all of them only if models have changed
            self.mpl_canvas.update_map_grid_lead_days(
                check_all=(len(models_to_remove) > 0) or (len(models_to_read) > 0)
            )

            # get elements whose abilities depend on having or not only gridded model data
            elements = {self.mpl_canvas.map_z1: "combobox", 
                        self.mpl_canvas.map_z2: "combobox", 
                        self.ch_select_all: "checkbox",
                        self.ch_intersect: "checkbox",
                        self.ch_extent: "checkbox"}
            if hasattr(self, 'navi_toolbar'):
                toolbar_actions = self.navi_toolbar.actions()

            # only gridded model data is loaded?
            if all(label_raw.endswith("::gridded") for label_raw in self.data_labels_raw):
                # disable statistic comboboxes and station selection options on menu
                for element, element_type in elements.items():
                    self.disable_element(element, element_type)

                # disable lasso
                if hasattr(self, 'navi_toolbar'):
                    for action in toolbar_actions:
                        if action.text() == "Lasso":
                            action.setEnabled(False)
                            break
            else:
                # enable statistic comboboxes and station selection options on menu
                for element, element_type in elements.items():
                    self.enable_element(element, element_type)

                # enable lasso
                if hasattr(self, 'navi_toolbar'):
                    for action in toolbar_actions:
                        if action.text() == "Lasso":
                            action.setEnabled(True)
                            break
                    
            # update temporal colocation
            self.mpl_canvas.handle_temporal_colocate_update()

            # unselect all/intersect/extent checkboxes
            self.mpl_canvas.unselect_map_checkboxes()

            # add networkspecies as items to networkspecies combobox
            all_plot_types = ["map", "timeseries", "periodic", "periodic_violin", "metadata",
                             "distribution", "histogram", "scatter", "statsummary", "boxplot", "taylor",
                             "fairmode_target", "fairmode_statsummary", "contingencytable",
                             "heatmap", "table"]
            multispecies_plot_types = ["statsummary", "boxplot", "heatmap", "table"]
            sorted_networkspecies = sorted(self.networkspecies)
            
            for plot_type in all_plot_types:
                element = getattr(self.mpl_canvas, f"{plot_type}_networkspecies")
                previous_networkspeci = element.currentText()
                element.blockSignals(True)
                element.clear()
                element.addItems(sorted_networkspecies)
                if plot_type in multispecies_plot_types:
                    for row in range(element.model().rowCount()):
                        element.model().item(row).setCheckState(QtCore.Qt.Checked)
                # keep previous if valid
                elif previous_networkspeci in sorted_networkspecies:
                    element.setCurrentText(previous_networkspeci)
                element.blockSignals(False)
                
            # unset variable to allow updating of MPL canvas
            self.block_MPL_canvas_updates = False

            # update GHOST buttons
            self.update_ghost_buttons("handle_data_selection_update")

            # update MPL canvas
            self.mpl_canvas.update_MPL_canvas()
            
            # if first read, then set this now to be False
            if self.first_read:
                self.first_read = False

        # restore mouse cursor to normal
        self.busy_cursor.unset("handle_data_selection_update")

        # update performing read variable to false
        self.performing_read = False

        # unset variable to allow updating of MPL canvas
        self.block_MPL_canvas_updates = False

        # apply a pending dashboard_plots "-stat" now the read is done
        if hasattr(self, "mpl_canvas") and not getattr(
            self.mpl_canvas, "_dashboard_plots_pending_stat_applied", True
        ):
            self.mpl_canvas._apply_pending_dashboard_plot_stats()

    def reset_options(self):
        """Restore all filter fields, metadata, and coverage settings to their initial values."""

        # return if canvas updates blocked or not yet read data
        if (self.block_MPL_canvas_updates) or (not hasattr(self, "reading_ghost")):
            return

        # set mouse cursor
        self.busy_cursor.set("reset_options")

        # reset coverage fields
        init_coverage(self)
        update_coverage_fields(self)

        # reset period fields
        init_period(self)
        update_period_fields(self)

        # reset metadata
        init_metadata(self)

        # for non-GHOST delete valid station indices variables because we do not want to
        # remove the stations with 0 valid measurements before the filter has been updated,
        # this will happen later
        if hasattr(self, "valid_station_inds") and (not self.reading_ghost):
            delattr(self, "valid_station_inds")
            delattr(self, "valid_station_inds_temporal_colocation")

        update_metadata_fields(self)

        # reset bounds
        species_lower_limit = np.float32(
            self.parameter_dictionary[self.species[0]]["extreme_lower_limit"]
        )
        species_upper_limit = np.float32(
            self.parameter_dictionary[self.species[0]]["extreme_upper_limit"]
        )

        # set default limits
        self.le_minimum_value.setText(str(species_lower_limit))
        self.le_maximum_value.setText(str(species_upper_limit))

        # unfilter data
        self.mpl_canvas.handle_data_filter_update()

        # for non-GHOST, we call update_metadata_fields after filtering to remove the stations that have
        # 0 valid measurements, to do this we need to have valid_station_inds, which is obtained
        # after filtering
        if not self.reading_ghost:
            if self.station_cap:
                update_metadata_fields(self, cap=True)
            else:
                update_metadata_fields(self)

        # Restore mouse cursor to normal
        self.busy_cursor.unset("reset_options")

    def update_ghost_buttons(self, event_source):
        """Update the state of GHOST-exclusive buttons based on the current data selection."""

        # initalise all buttons as being inactive
        qa_active = False
        flags_active = False
        period_active = False
        ghost_features_active = False

        # see if MODEL is selected
        obs_active = self.switch.currentOption() in ['OBS', 'BOTH']

        # if have a GHOST network then QA and flags are active
        # also GHOST features are not set to min then period is also active
        # everything depends on obs_active, if MODEL is selected, the fields must stay disabled
        for network in self.selected_observations:
            if check_for_ghost(network):
                qa_active = obs_active
                flags_active = obs_active
                if self.ghost_features != "min":
                    period_active = obs_active
                break
            # if are reading ACTRIS network then QA and flags are active
            elif network == "actris/actris":
                qa_active = obs_active
                flags_active = obs_active
                break

        # GHOST features are only active if all selected networks are from GHOST (the GHOST
        # version is always active, as the GHOST networks offered depend on it)
        all_ghost = bool(self.selected_observations) and all(
            check_for_ghost(network) for network in self.selected_observations
        )
        ghost_features_active = all_ghost and obs_active

        # update buttons
        if event_source == "update_configuration_bar_fields":
            if qa_active:
                self.bu_QA = self.enable_element(self.bu_QA, "button")
            else:
                self.bu_QA = self.disable_element(self.bu_QA, "button")
            if flags_active:
                self.bu_flags = self.enable_element(self.bu_flags, "button")
            else:
                self.bu_flags = self.disable_element(self.bu_flags, "button")
            self.cb_ghost_version = self.enable_element(self.cb_ghost_version, "combobox")
            if ghost_features_active:
                self.cb_ghost_features = self.enable_element(self.cb_ghost_features, "combobox")
            else:
                self.cb_ghost_features = self.disable_element(self.cb_ghost_features, "combobox")
        elif event_source == "handle_data_selection_update":
            if period_active:
                self.bu_period = self.enable_element(self.bu_period, "button")
            else:
                self.bu_period = self.disable_element(self.bu_period, "button")


# generate Providentia dashboard
def main(**kwargs):
    """
    Initialise the application environment and launch the Providentia dashboard.

    Parameters
    ----------
    **kwargs : dict
        Arbitrary keyword arguments passed to the Dashboard class constructor.
    """

    # pause briefly to allow QT modules time to correctly initilise
    time.sleep(0.1)

    # create application
    q_app = QtWidgets.QApplication(sys.argv)

    # set Fusion style
    q_app.setStyle("Fusion")

    # explicitely set colour palette to avoid issues with dark modes (e.g. on Mac)
    p = q_app.palette()
    dcp = yaml.safe_load(
        open(join(PROVIDENTIA_ROOT, "settings/internal/dashboard_colour_palette.yaml"))
    )
    p.setColor(QtGui.QPalette.Dark, QtGui.QColor(*dcp["Dark"]))
    p.setColor(QtGui.QPalette.Light, QtGui.QColor(*dcp["Light"]))
    p.setColor(QtGui.QPalette.Window, QtGui.QColor(*dcp["Window"]))
    p.setColor(QtGui.QPalette.WindowText, QtGui.QColor(*dcp["WindowText"]))
    p.setColor(QtGui.QPalette.Base, QtGui.QColor(*dcp["Base"]))
    p.setColor(QtGui.QPalette.AlternateBase, QtGui.QColor(*dcp["AlternateBase"]))
    p.setColor(QtGui.QPalette.ToolTipBase, QtGui.QColor(*dcp["ToolTipBase"]))
    p.setColor(QtGui.QPalette.ToolTipText, QtGui.QColor(*dcp["ToolTipText"]))
    p.setColor(QtGui.QPalette.Button, QtGui.QColor(*dcp["Button"]))
    p.setColor(QtGui.QPalette.ButtonText, QtGui.QColor(*dcp["ButtonText"]))
    p.setColor(QtGui.QPalette.BrightText, QtGui.QColor(*dcp["BrightText"]))
    p.setColor(QtGui.QPalette.Highlight, QtGui.QColor(*dcp["Highlight"]))
    p.setColor(QtGui.QPalette.HighlightedText, QtGui.QColor(*dcp["HighlightedText"]))
    p.setColor(QtGui.QPalette.Link, QtGui.QColor(*dcp["Link"]))
    p.setColor(QtGui.QPalette.LinkVisited, QtGui.QColor(*dcp["LinkVisited"]))
    p.setColor(QtGui.QPalette.Mid, QtGui.QColor(*dcp["Mid"]))
    p.setColor(QtGui.QPalette.Midlight, QtGui.QColor(*dcp["Midlight"]))
    p.setColor(QtGui.QPalette.PlaceholderText, QtGui.QColor(*dcp["PlaceholderText"]))
    p.setColor(QtGui.QPalette.Shadow, QtGui.QColor(*dcp["Shadow"]))
    p.setColor(QtGui.QPalette.Text, QtGui.QColor(*dcp["Text"]))
    q_app.setPalette(p)

    # apply a settings field being edited when a click finishes anywhere
    # else, whatever that click lands on - see MenuEditCommitFilter
    q_app.installEventFilter(MenuEditCommitFilter(q_app))

    # set application name and icon
    q_app.setWindowIcon(QtGui.QIcon(join(PROVIDENTIA_ROOT, "assets/logo.icns")))
    q_app.setApplicationName("Providentia")
    q_app.setApplicationDisplayName("Providentia")
    q_app.setDesktopFileName("Providentia")

    # open Providentia - kept in a variable so the window cannot be collected
    dashboard = Dashboard(**kwargs)
    exit_code = q_app.exec_()

    # exit without finalising the interpreter, as PyQt's atexit handler
    # intermittently crashed on objects Qt had already destroyed
    logging.shutdown()
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(exit_code)
