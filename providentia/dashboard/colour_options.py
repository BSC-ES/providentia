""" Colourmaps, projections and land and ocean colours offered in the dashboard comboboxes, with their icons """

import matplotlib
from PyQt5 import QtCore, QtGui

from providentia.auxiliar import CURRENT_PATH, join


# qualitative colourmaps are a fixed handful of unordered category colours,
# not a continuum - drawn continuously they read as arbitrary bands, and asked
# for more chunks than they have colours they repeat themselves, leaving two
# value ranges the same colour. Nothing errors, so they are excluded here
_QUALITATIVE_COLOURMAPS = {
    "Accent",
    "Dark2",
    "Paired",
    "Pastel1",
    "Pastel2",
    "Set1",
    "Set2",
    "Set3",
    "tab10",
    "tab20",
    "tab20b",
    "tab20c",
}


def get_valid_colourmaps():
    """
    Get the names of every colourmap registered with matplotlib.

    The "_r" (reversed) variants are included: reversing carries meaning here,
    as a statistic whose best value is its maximum is drawn with the reverse
    of the colourmap used for one whose best value is its minimum (see
    settings/colourmaps.yaml), so they have to be selectable.

    Returns
    -------
    list of str
        Sorted colourmap names, valid to pass to matplotlib.colormaps[name]
        or matplotlib.pyplot.get_cmap().
    """

    return sorted(
        name
        for name in matplotlib.colormaps
        if name not in _QUALITATIVE_COLOURMAPS
        and name.removesuffix("_r") not in _QUALITATIVE_COLOURMAPS
    )


def make_colourmap_icon(name, width=64, height=13):
    """
    Render a small horizontal gradient swatch showing a matplotlib
    colourmap's actual colours, for use as a QComboBox item icon.

    Parameters
    ----------
    name : str
        A valid matplotlib colourmap name (see get_valid_colourmaps()).
    width : int, optional
        Icon width in pixels (default is 64).
    height : int, optional
        Icon height in pixels (default is 13).

    Returns
    -------
    QtGui.QIcon
        Icon showing the colourmap as a rounded gradient swatch.
    """

    cmap = matplotlib.colormaps[name]
    pixmap = QtGui.QPixmap(width, height)
    pixmap.fill(QtCore.Qt.transparent)

    painter = QtGui.QPainter(pixmap)
    painter.setRenderHint(QtGui.QPainter.Antialiasing)
    gradient = QtGui.QLinearGradient(0, 0, width, 0)
    n_stops = 16
    for stop_ii in range(n_stops):
        fraction = stop_ii / (n_stops - 1)
        r, g, b, a = cmap(fraction)
        gradient.setColorAt(fraction, QtGui.QColor.fromRgbF(r, g, b, a))
    painter.setPen(QtGui.QPen(QtGui.QColor("#C0CBD1"), 1))
    painter.setBrush(QtGui.QBrush(gradient))
    painter.drawRoundedRect(0, 0, width - 1, height - 1, 3, 3)
    painter.end()

    return QtGui.QIcon(pixmap)


def select_colourmap(combobox, name):
    """
    Select a colourmap in a combobox already populated by
    populate_colourmap_combobox(), leaving its items alone.

    Rebuilding the list to change the selection means regenerating every
    swatch icon, which is wasted work when only the selection is changing.

    Parameters
    ----------
    combobox : QtWidgets.QComboBox
        Combobox to change the selection of.
    name : str
        Colourmap name to select. Ignored if it is not in the combobox.
    """

    index = combobox.findText(name)
    if index != -1:
        combobox.setCurrentIndex(index)


def populate_colourmap_combobox(combobox, current=None):
    """
    Fill a QComboBox with every valid matplotlib colourmap, each shown with a
    gradient swatch icon of its actual colours.

    Parameters
    ----------
    combobox : QtWidgets.QComboBox
        Combobox to populate (cleared first).
    current : str, optional
        Colourmap name to select initially. Falls back to the first (alpha-
        betically) colourmap if this isn't a valid colourmap name.
    """

    combobox.clear()
    combobox.setIconSize(QtCore.QSize(64, 13))
    valid_colourmaps = get_valid_colourmaps()
    for name in valid_colourmaps:
        combobox.addItem(make_colourmap_icon(name), name)

    # ComboBox is editable, and setCurrentText() sets its internal line edit
    # without syncing the closed-box icon, leaving a stale swatch -
    # setCurrentIndex() goes through the real selection path instead
    target_text = current if current in valid_colourmaps else valid_colourmaps[0]
    combobox.setCurrentIndex(valid_colourmaps.index(target_text))


def make_projection_icon(name, width=34, height=18):
    """
    Build a small icon showing a projection's actual world outline (land +
    the projection's own boundary shape - an ellipse for Mollweide, a circle
    for Orthographic, a hexagon for EckertI, etc - pre-rendered with cartopy;
    see providentia/resources/projections/), for use as a QComboBox item
    icon. Unlike make_colourmap_icon()/make_colour_icon(), there's no
    separate card frame drawn here - the projection's boundary *is* the
    icon's shape, which is the whole point of showing it.

    Parameters
    ----------
    name : str
        A valid projection name (see available_projections in
        available_inputs.yaml).
    width : int, optional
        Icon width in pixels (default is 34).
    height : int, optional
        Icon height in pixels (default is 18).

    Returns
    -------
    QtGui.QIcon
        Icon showing the projection's true outline shape.
    """

    pixmap = QtGui.QPixmap(width, height)
    pixmap.fill(QtCore.Qt.transparent)

    painter = QtGui.QPainter(pixmap)
    painter.setRenderHint(QtGui.QPainter.Antialiasing)
    painter.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)

    PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
    projection_path = join(
        PROVIDENTIA_ROOT, f"providentia/resources/projections/{name}.png"
    )
    projection_pixmap = QtGui.QPixmap(projection_path)
    if not projection_pixmap.isNull():
        projection_pixmap = projection_pixmap.scaled(
            width,
            height,
            QtCore.Qt.KeepAspectRatio,
            QtCore.Qt.SmoothTransformation,
        )
        x = (width - projection_pixmap.width()) // 2
        y = (height - projection_pixmap.height()) // 2
        painter.drawPixmap(x, y, projection_pixmap)
    painter.end()

    return QtGui.QIcon(pixmap)


def populate_projection_combobox(combobox, current, valid_projections):
    """
    Fill a QComboBox with every valid map projection, each shown with an icon
    of its actual world outline.

    Parameters
    ----------
    combobox : QtWidgets.QComboBox
        Combobox to populate (cleared first).
    current : str
        Projection name to select initially. Falls back to the first
        (alphabetically) projection if this isn't a valid projection name.
    valid_projections : list of str
        Projections of the menu, available_projections in available_inputs.yaml.
    """

    combobox.clear()
    combobox.setIconSize(QtCore.QSize(34, 18))
    for name in valid_projections:
        combobox.addItem(make_projection_icon(name), name)

    # see populate_colourmap_combobox() for why this is setCurrentIndex(),
    # not setCurrentText()
    target_text = current if current in valid_projections else valid_projections[0]
    combobox.setCurrentIndex(valid_projections.index(target_text))


# curated so every option reads clearly at swatch size and stays muted enough
# not to compete with the station colours on top. Hex matches the
# map.land_polygon/map.ocean_polygon defaults in plot_characteristics.yaml, so
# the shipped colours show as selected on first open
LAND_COLOUR_OPTIONS = {
    "Light grey": "#D9D9D9",
    "Grey": "#B0B0B0",
    "Beige": "#E8DCC8",
    "Sand": "#EDE0C8",
    "Light green": "#C8DCC0",
    "Green": "#8FBC8F",
    "Off white": "#E8E8E8",
    "White": "#FFFFFF",
    "Charcoal": "#5A5A5A",
    # dark end of the range, so the map as a whole can be turned dark
    # (pair with one of the dark ocean options below) rather than only
    # ever being a light basemap with a single dark shade available
    "Dark grey": "#3A3A3A",
    "Dark slate": "#2F3640",
    "Dark green": "#2B3B30",
    "Near black": "#1E1E1E",
}

OCEAN_COLOUR_OPTIONS = {
    "Soft blue": "#DCE6ED",
    "Sky blue": "#AED6F1",
    "Steel blue": "#7FA8C9",
    "Deep blue": "#2C5F8A",
    "Navy": "#1B4B8F",
    "Teal": "#4FB6CE",
    "Grey": "#D5D8DC",
    "Off white": "#FAFAFA",
    "White": "#FFFFFF",
    # dark counterparts to the land options above
    "Dark grey": "#33383D",
    "Dark slate": "#22303C",
    "Midnight": "#121C26",
    "Near black": "#0D0D0D",
}


# ready-made land/ocean/colourmap combinations, chosen so the basemap stays
# quiet enough for the station colours to carry the information. "Custom" is
# not a preset - it is what the selector shows once land, ocean or colourmap


def make_colour_icon(hex_colour, width=34, height=13):
    """
    Render a small flat colour swatch icon, for use as a QComboBox item icon
    (see make_colourmap_icon()/make_projection_icon() for the same idea
    applied to colourmaps and projections).

    Parameters
    ----------
    hex_colour : str
        Colour as a "#RRGGBB" string.
    width : int, optional
        Icon width in pixels (default is 34).
    height : int, optional
        Icon height in pixels (default is 13).

    Returns
    -------
    QtGui.QIcon
        Icon showing the colour as a rounded swatch.
    """

    pixmap = QtGui.QPixmap(width, height)
    pixmap.fill(QtCore.Qt.transparent)

    painter = QtGui.QPainter(pixmap)
    painter.setRenderHint(QtGui.QPainter.Antialiasing)
    painter.setPen(QtGui.QPen(QtGui.QColor("#C0CBD1"), 1))
    painter.setBrush(QtGui.QBrush(QtGui.QColor(hex_colour)))
    painter.drawRoundedRect(0, 0, width - 1, height - 1, 3, 3)
    painter.end()

    return QtGui.QIcon(pixmap)


def populate_colour_combobox(combobox, options, current):
    """
    Fill a QComboBox with a curated set of named colours, each shown with a
    flat swatch icon.

    Parameters
    ----------
    combobox : QtWidgets.QComboBox
        Combobox to populate (cleared first).
    options : dict
        {label: "#RRGGBB"} - e.g. LAND_COLOUR_OPTIONS or OCEAN_COLOUR_OPTIONS.
    current : str
        Hex colour to select initially (matched against options' values, not
        the labels). Falls back to the first option if not a match.
    """

    combobox.clear()
    combobox.setIconSize(QtCore.QSize(34, 13))
    labels = list(options.keys())
    for label, hex_colour in options.items():
        combobox.addItem(make_colour_icon(hex_colour), label)

    matches = [label for label, hex_colour in options.items() if hex_colour == current]
    target_label = matches[0] if matches else labels[0]
    # see populate_colourmap_combobox() for why this is setCurrentIndex(),
    # not setCurrentText()
    combobox.setCurrentIndex(labels.index(target_label))
