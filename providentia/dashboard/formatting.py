""" Formatting of dashboard PyQt elements: the stylesheet of the operating system and the functions applying it """

import copy
import platform
from textwrap import wrap

import numpy as np
from PyQt5 import QtCore, QtWidgets
import yaml

from providentia.auxiliar import CURRENT_PATH, join

PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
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


def define_style(defined_style, is_base_widget, format_name, format_val, PyQt5_obj):
    """Set or append style to a PyQt5 object.

    Parameters
    ----------
    defined_style : str
        Style
    is_base_widget : bool
        If the object is a base widget (i.e. not a pseudo-element)
    format_name : str
        Style key to edit
    format_val : str
        Style value to apply
    PyQt5_obj : PyQt5 object
        Object to edit style of

    Returns
    -------
    str
        Updated defined style
    """

    if is_base_widget and format_name in [
        "height",
        "width",
        "min-height",
        "min-width",
        "max-height",
        "max-width",
    ]:
        if format_name == "height":
            PyQt5_obj.setFixedHeight(int(format_val))
        elif format_name == "width":
            PyQt5_obj.setFixedWidth(int(format_val))
        elif format_name == "min-height":
            PyQt5_obj.setMinimumHeight(int(format_val))
        elif format_name == "min-width":
            PyQt5_obj.setMinimumWidth(int(format_val))
        elif format_name == "max-height":
            PyQt5_obj.setMaximumHeight(int(format_val))
        elif format_name == "max-width":
            PyQt5_obj.setMaximumWidth(int(format_val))
    else:
        defined_style += "{}: {};".format(format_name, format_val)

    return defined_style


def set_formatting(
    PyQt5_obj, format, valid_obj=None, disabled=False, extra_arguments={}
):
    """
    Function that takes a PyQt5 object and applies some defined formatting

    Parameters
    ----------
    PyQt5_obj : object
        PyQt5 element
    format : dict
        Format dictionary
    valid_obj : list
        PyQt5 element to format
    disabled : bool
        Whether we want to format the disabled version of the object
    extra_arguments : list
        Extra arguments

    Returns
    -------
    object
        PyQt5 element with new format
    """

    # initialise style
    full_defined_style = ""

    # iterate through formatting dictionary and apply defined font modifiers/object formatting values
    for obj_type in format:
        if valid_obj:
            if obj_type not in valid_obj:
                continue
        if len(extra_arguments) > 0:
            if obj_type in extra_arguments:
                cut_extra_arguments = extra_arguments[obj_type]
            else:
                cut_extra_arguments = copy.deepcopy(extra_arguments)
        else:
            cut_extra_arguments = {}

        # check if the object is a base widget (i.e. not a pseudo-element like QComboBox::down-arrow)
        is_base_widget = "::" not in obj_type

        defined_style = ""
        for format_name, format_val in format[obj_type].items():
            if format_name in cut_extra_arguments:
                format_val = cut_extra_arguments[format_name]
                del cut_extra_arguments[format_name]
            defined_style = define_style(
                defined_style, is_base_widget, format_name, format_val, PyQt5_obj
            )

        # have remaining extra arguments to add?
        if len(cut_extra_arguments) > 0:
            for format_name, format_val in cut_extra_arguments.items():
                defined_style = define_style(
                    defined_style, is_base_widget, format_name, format_val, PyQt5_obj
                )

        # inject arrow image path for any down-arrow pseudo-element
        if "::down-arrow" in obj_type:
            # when dropdown is open, show arrow looking up
            if obj_type.endswith(":on"):
                arrow_file = "arrow_up.png"
            # when closed, arrow looking down
            else:
                arrow_file = "arrow_down.png"
            arrow_path = join(PROVIDENTIA_ROOT, f"assets/{arrow_file}")
            defined_style += f'image: url("{arrow_path}");'

        if disabled:
            defined_style = "{}:disabled {{ {} }} ".format(obj_type, defined_style)
        else:
            defined_style = "{} {{ {} }} ".format(obj_type, defined_style)
        full_defined_style += defined_style

    # apply style sheet
    PyQt5_obj.setStyleSheet(full_defined_style)

    return PyQt5_obj


def wrap_tooltip_text(tooltip_text, max_width, format_type):
    """
    Function which takes the text for a tooltip and wraps it by the screen pixel width.
    It does this by estimating the pixel width of the tooltip text (as formatted),
    and then gets the ratio exceedance over the screen pixel width.
    If there is an exceedance (i.e. > 1), the text is then broken into n max_char pieces
    based on the position of the first exceedance in the text
    (i.e. the part of the text which first exceeds the screen pixel width).

    Parameters
    ----------
    tooltip_text : str
        Tooltip text
    max_width : int
        Maximum width accepted
    format_type : str
        Element type

    Returns
    -------
    str
        Updated tooltip text
    """

    tooltip_label = set_formatting(
        QtWidgets.QLabel(text=tooltip_text),
        formatting_dict[format_type],
        valid_obj=["QToolTip"],
    )
    tooltip_width = (
        tooltip_label.fontMetrics().boundingRect(tooltip_label.text()).width()
    )
    if tooltip_width > max_width:
        ratio = tooltip_width / max_width
        max_char = int(np.floor((len(tooltip_text) / ratio) * 1.0))
        tooltip_text = "\n".join(wrap(tooltip_text, max_char))

    return tooltip_text


def center(window):
    """
    Center window
    Reference: https://wiki.qt.io/How_to_Center_a_Window_on_the_Screen

    Parameters
    ----------
    window : MessageBox
        Message box
    """

    window.setGeometry(
        QtWidgets.QStyle.alignedRect(
            QtCore.Qt.LeftToRight,
            QtCore.Qt.AlignCenter,
            window.size(),
            QtWidgets.qApp.desktop().availableGeometry(),
        )
    )


def set_highlight_color(widget, highlight_color):
    """
    Set colour used to highlight selected items and text in a widget and its children,
    instead of the dashboard palette highlight colour.
    A style sheet is used, as palettes are ignored in widgets whose parents have a
    style sheet (e.g. the canvas, which has a style sheet for its tooltips)

    Parameters
    ----------
    widget : QtWidgets.QWidget
        Widget
    highlight_color : str
        Colour name or hex code
    """

    widget.setStyleSheet(
        "* {{ selection-background-color: {0}; selection-color: white; }}".format(
            highlight_color
        )
    )
