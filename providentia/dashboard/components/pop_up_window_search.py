""" PopUpWindowSearch: the search of a pop-up menu page - its box, the matching of the fields, and narrowing the page down to the matches """

import copy
from difflib import SequenceMatcher
from functools import partial
import re
import time

from PyQt5 import QtCore, QtWidgets

from ..formatting import formatting_dict, set_formatting, wrap_tooltip_text


class PopUpWindowSearch:
    """
    Search of a pop-up menu page: its box, the matching of a query against the
    field labels, and narrowing the page down to the fields matching what has
    been typed - or, on the metadata menu's root page, listing the matching
    fields of the pages below in a column of their own. Created by the pop-up
    for each page, as its search.
    """

    def __init__(self, popup_instance):
        """
        Set up the search of a pop-up menu page: which fields it can narrow
        down, whether it reaches into the pages below, and its search box

        Parameters
        ----------
        popup_instance : PopUpWindow
            The pop-up menu page
        """

        self.popup_instance = popup_instance
        menu_current = popup_instance.menu_current
        menu_current_keys = list(menu_current.keys())

        # check if page has fields a search could narrow down
        self.searchable_menu_types = [
            menu_type
            for menu_type in ["checkboxes", "rangeboxes", "navigation_buttons", "models"]
            if menu_type in menu_current_keys
            and len(menu_current[menu_type].get("labels", [])) > 0
        ]

        # a search on the root page of a menu whose buttons lead to further
        # fields (i.e. metadata) reaches into those pages rather than only
        # matching the button labels, as the fields being looked for are a
        # level below - see build_results()
        self.results = {}
        self.descends = (len(popup_instance.menu_levels) == 0) and any(
            self.submenu_fields()
        )

        # search box, sat by the pop-up with its buttons so the two read as
        # one row - only on a page with fields to narrow down
        self.box = None
        if self.searchable_menu_types:
            self.box = set_formatting(
                QtWidgets.QLineEdit(),
                formatting_dict["popup_lineedit_search"],
            )
            self.box.setPlaceholderText("Search fields")
            self.box.setClearButtonEnabled(True)
            self.box.setToolTip(
                "Show only the fields matching the search. Case, spaces, "
                "underscores and dashes are ignored"
            )
            # debounced so rapid typing only searches once it pauses
            self.debounce_timer = QtCore.QTimer(popup_instance)
            self.debounce_timer.setSingleShot(True)
            self.debounce_timer.timeout.connect(self.run_debounced_search)
            self.box.textChanged.connect(self.schedule_search)

    def schedule_search(self, query):
        """
        Function which (re)starts the search debounce timer on every change
        to the search box.

        Parameters
        ----------
        query : str
            Text currently in the search box (unused - the timer rereads it)
        """

        self.debounce_timer.start(150)

        return None

    def run_debounced_search(self):
        """Function which runs the search once the debounce timer fires."""

        self.handle(self.box.text())

        return None

    def handle(self, query):
        """
        Function which narrows the page down to the fields matching what has
        been typed into the search box, upon every change to it.

        Parameters
        ----------
        query : str
            Text currently in the search box
        """

        # the metadata root page keeps its own column of buttons whole, as the
        # fields being searched for are a level below it and are shown in a
        # results column of their own instead
        if self.descends:
            self.build_results(query)
            return None

        for menu_type in self.popup_instance.grids:
            # a multispecies row is a filter being built up rather than a
            # named field, so there is nothing to search through
            if menu_type == "multispecies":
                continue
            labels = list(self.popup_instance.menu_current[menu_type].get("labels", []))
            matched = PopUpWindowSearch.field_labels(query, labels)
            self.filter_grid(menu_type, set(matched))

        return None

    def build_results(self, query):
        """
        Function which fills the right half of the page with the fields below
        it matching what has been typed into the search box.

        Used by the metadata menu's root page, which holds only the buttons
        into the five metadata types. Those move into the left half whole, so
        nothing is lost from sight, and the matches are listed alongside
        them: a numeric field with its min, max and apply controls, so
        it can be set without leaving the page, and a text field as the button
        onto its own page of values.

        Parameters
        ----------
        query : str
            Text currently in the search box
        """

        fields = self.submenu_fields()
        matched = (
            PopUpWindowSearch.field_labels(query, [field[3] for field in fields])
            if query.strip()
            else []
        )

        results_grid = self.results["grid"]

        # empty the column of the last search's results
        while results_grid.count():
            item = results_grid.takeAt(0)
            if item.widget() is not None:
                item.widget().setParent(None)

        # with nothing searched for the results half is taken away, and the
        # menu's own column goes back to the middle of the whole window
        if not query.strip():
            self.results["container"].hide()
            self.fit_results_column()
            return None

        # otherwise the page stays split even when nothing matches, rather
        # than the menu's column jumping back to the middle and out again as
        # a search is typed, and says so in place of the results
        self.results["container"].show()
        if not matched:
            results_grid.addWidget(
                set_formatting(
                    QtWidgets.QLabel(self.popup_instance, text="No fields match"),
                    formatting_dict["popup_label"],
                ),
                0,
                0,
                QtCore.Qt.AlignLeft,
            )
            QtCore.QTimer.singleShot(0, self.fit_results_column)
            return None

        # results run into further columns once one is full, as the menu's own
        # grids do, rather than off the bottom of the window
        row_height = int(
            formatting_dict["popup_button"]["QPushButton"]["height"]) + 3
        occupied_vertical_space = (
            (self.popup_instance.page_margin * 2)
            + int(formatting_dict["popup_title"]["QLabel"]["height"])
            + (self.popup_instance.layout_spacing * 2)
            + int(formatting_dict["popup_button"]["QPushButton"]["height"])
            + int(formatting_dict["popup_subtitle"]["QLabel"]["height"])
            + 3
            + int(formatting_dict["popup_label_column_header"]
                  ["QLabel"]["height"])
            + 3
            + (self.results["scroll_area"].horizontalScrollBar().height() * 2.0)
        )
        rows_per_column = max(
            1,
            int(
                (self.popup_instance.full_window_geometry.height() - occupied_vertical_space)
                // row_height
            ),
        )

        # column headers, only worth showing once a numeric field is among the
        # results, as they head its min/max/apply controls
        if any(fields[field_ii][1] == "rangeboxes" for field_ii in matched):
            for column_start in range(
                0, len(matched), rows_per_column
            ):
                column_n = (column_start // rows_per_column) * 4
                for header_ii, text in enumerate(["Min", "Max", "A"]):
                    results_grid.addWidget(
                        set_formatting(
                            QtWidgets.QLabel(self.popup_instance, text=text),
                            formatting_dict["popup_label_column_header"],
                        ),
                        0,
                        column_n + header_ii + 1,
                        QtCore.Qt.AlignCenter,
                    )

        for result_ii, field_ii in enumerate(matched):
            row_n = (result_ii % rows_per_column) + 1
            column_n = (result_ii // rows_per_column) * 4
            menu_level, menu_type, label_ii, label = fields[field_ii]
            submenu = self.popup_instance.menu_current[menu_level][menu_type]
            tooltip = ""
            if len(submenu.get("tooltips", [])) > label_ii:
                tooltip = wrap_tooltip_text(
                    "{} ({})".format(
                        submenu["tooltips"][label_ii], menu_level),
                    self.popup_instance.full_window_geometry.width(),
                    "popup_label",
                )

            # a text field is filtered by picking from its values, so the
            # result is the button onto that page
            if menu_type == "navigation_buttons":
                result_button = set_formatting(
                    QtWidgets.QPushButton(
                        str(label)), formatting_dict["popup_button"]
                )
                result_button.setToolTip(tooltip)
                result_button.clicked.connect(
                    partial(self.open_result_page, [menu_level, label])
                )
                results_grid.addWidget(
                    result_button, row_n, column_n, QtCore.Qt.AlignLeft
                )
                continue

            # a numeric field is set by its bounds, so those are shown here
            # and written straight back to the page they belong to
            result_label = set_formatting(
                QtWidgets.QLabel(self.popup_instance, text=str(
                    label)), formatting_dict["popup_label"]
            )
            result_label.setToolTip(tooltip)
            results_grid.addWidget(
                result_label, row_n, column_n, QtCore.Qt.AlignLeft
            )

            for element_ii, element in enumerate(["current_lower", "current_upper"]):
                rangebox = set_formatting(
                    QtWidgets.QLineEdit(
                    ), formatting_dict["popup_lineedit_rangebox"]
                )
                rangebox.setText(str(submenu[element][label_ii]))
                # show the value from its start, not its end
                rangebox.setCursorPosition(0)
                rangebox.textChanged.connect(
                    partial(self.handle_result_range,
                            submenu, element, label_ii)
                )
                results_grid.addWidget(
                    rangebox, row_n, column_n + element_ii + 1, QtCore.Qt.AlignLeft
                )

            apply_box = set_formatting(
                QtWidgets.QCheckBox(""), formatting_dict["popup_checkbox"]
            )
            if label in list(submenu["apply_selected"]):
                apply_box.setCheckState(QtCore.Qt.Checked)
            apply_box.stateChanged.connect(
                partial(self.handle_result_apply, submenu, label)
            )
            results_grid.addWidget(
                apply_box, row_n, column_n + 3, QtCore.Qt.AlignLeft)

        # left to the next turn of the event loop, as a widget only settles on
        # the size it needs once it has been through one
        QtCore.QTimer.singleShot(0, self.fit_results_column)

        return None

    def create_results_column(self):
        """
        Function which adds the half of the page search results are listed
        in, to the right of the half holding the menu's own columns (see
        create_grid()).

        The two halves are the same width whatever either holds, so that
        filling this one never moves the menu's columns. Results too wide for
        it are scrolled through sideways. Hidden until something is searched
        for, leaving the menu's half the whole window.
        """

        scroll_area_content = QtWidgets.QWidget()
        results_grid = QtWidgets.QGridLayout(scroll_area_content)
        results_grid.setAlignment(QtCore.Qt.AlignTop | QtCore.Qt.AlignHCenter)
        results_grid.setHorizontalSpacing(15)
        results_grid.setVerticalSpacing(3)
        scroll_area = QtWidgets.QScrollArea()
        scroll_area.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        scroll_area.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAsNeeded)
        scroll_area.setWidgetResizable(True)
        scroll_area.setFrameShape(0)
        scroll_area.setWidget(scroll_area_content)
        scroll_area.setSizePolicy(
            QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred
        )

        # kept outside results_grid so clearing it each search doesn't touch it
        title_label = set_formatting(
            QtWidgets.QLabel(self.popup_instance, text="Search results"),
            formatting_dict["popup_subtitle"],
        )
        title_label.setAlignment(QtCore.Qt.AlignCenter)
        container = QtWidgets.QWidget()
        container_layout = QtWidgets.QVBoxLayout(container)
        container_layout.setContentsMargins(0, 0, 0, 0)
        container_layout.setSpacing(3)
        container_layout.addWidget(title_label, 0, QtCore.Qt.AlignHCenter)
        container_layout.addWidget(scroll_area, 1)

        self.popup_instance.horizontal_parent.addWidget(container, 1)
        container.hide()
        self.results = {
            "scroll_area": scroll_area,
            "grid": results_grid,
            "container": container,
        }

        return None

    def fit_results_column(self):
        """
        Function which gives the search results column the height its
        contents need - a column filled after the window was laid out is
        otherwise left at the height it was given when empty.
        """

        scroll_area = self.results["scroll_area"]
        content_layout = self.results["grid"]
        content_layout.invalidate()
        content_layout.activate()
        content_hint = content_layout.sizeHint()

        wanted_height = 0
        if content_layout.count() > 0:
            wanted_height = content_hint.height()
            # results too wide for the column are scrolled through sideways,
            # and the scrollbar takes a strip of the height with it
            if content_hint.width() > scroll_area.viewport().width():
                wanted_height += scroll_area.horizontalScrollBar().sizeHint().height()
        scroll_area.setMinimumHeight(
            min(wanted_height, self.popup_instance.full_window_geometry.height())
        )
        scroll_area.updateGeometry()

        return None

    def handle_result_range(self, rangeboxes, element, label_ii, text):
        """
        Function which writes a bound set in the search results column back to
        the menu page the field belongs to, upon it being typed.

        Written as it is typed rather than when the window closes, as the
        results are rebuilt on every change to the search box and so are gone
        by then.

        Parameters
        ----------
        rangeboxes : dict
            Rangeboxes of the menu level the field belongs to
        element : str
            Bound being set, "current_lower" or "current_upper"
        label_ii : int
            Position of the field within that menu level
        text : str
            Value that has been typed
        """

        rangeboxes[element][label_ii] = text

        return None

    def handle_result_apply(self, rangeboxes, label, state):
        """
        Function which adds or removes a field from those to filter by, upon
        its apply box being checked in the search results column.

        Parameters
        ----------
        rangeboxes : dict
            Rangeboxes of the menu level the field belongs to
        label : str
            Field the apply box belongs to
        state : int
            Check state of the box
        """

        apply_selected = [
            selected for selected in list(rangeboxes["apply_selected"]) if selected != label
        ]
        if state == QtCore.Qt.Checked:
            apply_selected.append(label)
        rangeboxes["apply_selected"] = apply_selected

        return None

    def open_result_page(self, menu_levels):
        """
        Function which opens the page a search result sits on, upon clicking
        it in the results column.

        Parameters
        ----------
        menu_levels : list
            Sequence of keys leading to the page holding the field
        """

        # the pop-up's own class, which this module cannot import (the
        # pop-up imports it)
        self.popup_instance.new_window = type(self.popup_instance)(
            self.popup_instance.read_instance,
            self.popup_instance.menu_root,
            list(menu_levels),
            self.popup_instance.full_window_geometry,
        )

        # sleep briefly to allow new page to be generated
        time.sleep(0.1)

        # close current pop-up page
        self.popup_instance.close()

        return None

    def filter_grid(self, menu_type, visible_labels):
        """
        Function which lays a menu type's grid out again with only the wanted
        rows in it, closing up the space left by the rest.

        The rows are the ones built by create_grid(), moved rather than
        rebuilt, so that anything selected or typed into them survives a
        search - and stays where the window's closure expects to find it, as
        it reads the rows back by position.

        Parameters
        ----------
        menu_type : str
            Menu type whose grid is being laid out again
        visible_labels : set
            Indices of the labels to keep
        """

        grid_info = self.popup_instance.grids[menu_type]
        grid = grid_info["grid"]
        grid_info["visible_labels"] = visible_labels

        # detaching from the scroll area avoids live geometry updates while
        # relaying out - ~20-30x faster for a large field (e.g. station name)
        scroll_area = grid_info["scroll_area"]
        container = scroll_area.takeWidget()
        container.setUpdatesEnabled(False)
        try:
            self._filter_grid_relayout(
                menu_type, grid_info, grid, visible_labels)
        finally:
            container.setUpdatesEnabled(True)
            scroll_area.setWidget(container)

        return None

    def _filter_grid_relayout(self, menu_type, grid_info, grid, visible_labels):
        """
        Does the actual work of filter_grid() - split out so the repaint
        hold in filter_grid() wraps it in a try/finally without an extra
        indent level over the whole method.
        """

        # take every row out of the grid, hiding what it holds - a widget left
        # out of the layout is still drawn where it last sat until it is
        for row in grid_info["rows"]:
            for widget in [row["subtitle"], row["label"]] + row["elements"]:
                if widget is None:
                    continue
                grid.removeWidget(widget)
                # only hide what is showing, so that a widget the page itself
                # hid (an unchecked model's forecast options, say) is not
                # brought back by a search
                if not widget.isHidden():
                    grid_info["hidden_by_search"].add(widget)
                    widget.hide()

        # the column headers follow the number of columns, so they are made
        # again rather than moved
        for header in grid_info["column_headers"]:
            header.setParent(None)
        grid_info["column_headers"] = []

        n_column_consumed = self.popup_instance.page_memory[menu_type]["n_column_consumed"]
        row_n = 0
        column_n = 0
        occupied_vertical_space = copy.deepcopy(grid_info["space_before_grid"])
        pending_subtitle = None

        def show_row_widget(widget, column, alignment):
            """Place one widget back in the grid, showing it if the search hid it."""

            grid.addWidget(
                widget, grid_info["start_row_n"] + row_n, column, alignment)
            if widget in grid_info["hidden_by_search"]:
                grid_info["hidden_by_search"].discard(widget)
                widget.show()

        for label_ii, row in enumerate(grid_info["rows"]):
            # a subtitle heads the rows beneath it, so it is only worth showing
            # once one of them has survived the search
            if row["subtitle"] is not None:
                pending_subtitle = row["subtitle"]

            if label_ii not in visible_labels:
                continue

            # start a new column once this one has no room left, exactly as
            # create_grid() does when first filling the grid
            if (
                self.popup_instance.full_window_geometry.height() - occupied_vertical_space
            ) <= int(grid_info["obj_height"]):
                column_n += n_column_consumed
                row_n = 0
                occupied_vertical_space = copy.deepcopy(
                    grid_info["space_before_grid"])

            if pending_subtitle is not None:
                show_row_widget(pending_subtitle, column_n,
                                QtCore.Qt.AlignLeft)
                pending_subtitle = None
                occupied_vertical_space += (
                    int(formatting_dict["popup_subtitle"]["QLabel"]["height"])
                    + grid_info["vertical_spacing"]
                )
                row_n += 1

            if row["label"] is not None:
                show_row_widget(row["label"], column_n, QtCore.Qt.AlignLeft)

            for element_ii, widget in enumerate(row["elements"]):
                # the label of a row takes the first column of the group, so
                # its elements start one along - as they were first placed
                column_offset = element_ii + \
                    1 if row["label"] is not None else element_ii
                show_row_widget(widget, column_n +
                                column_offset, QtCore.Qt.AlignLeft)

            row_n += 1
            occupied_vertical_space += (
                int(grid_info["obj_height"]) + grid_info["vertical_spacing"]
            )

        # put the column headers back over whatever columns are now in use
        if grid_info["have_column_headers"]:
            self.popup_instance.place_column_headers(menu_type, column_n)

        return None

    def hold_menu_columns(self):
        """
        Function which fixes the menu's own columns at the width their
        contents need, on a page whose search results sit beside them, so
        that they stay the same width - and so centred in their half -
        whatever is searched for.
        """

        available_width = self.popup_instance.full_window_geometry.width() - (self.popup_instance.page_margin * 2)
        for scroll_area in self.popup_instance.menu_type_scroll_areas:
            # taken from the layout rather than the widget, whose own hint is
            # capped short of what a wide grid needs
            content_layout = scroll_area.widget().layout()
            content_layout.invalidate()
            content_layout.activate()
            scroll_area.setFixedWidth(
                min(content_layout.sizeHint().width(), available_width)
            )

        return None

    def submenu_fields(self):
        """
        Function which gathers the fields sitting one level below the current
        page, as (menu level, menu type, index, label) for each.

        Used by the metadata menu, whose root page holds nothing but buttons
        into the five metadata types: the fields a search is after are inside
        those pages, so the search reaches into them rather than only matching
        the button labels.

        Returns
        -------
        list
            One entry per field found below this page
        """

        fields = []
        if "navigation_buttons" not in self.popup_instance.menu_current:
            return fields

        for menu_level in self.popup_instance.menu_current["navigation_buttons"].get("labels", []):
            submenu = self.popup_instance.menu_current.get(menu_level)
            if not isinstance(submenu, dict):
                continue
            for menu_type in ["rangeboxes", "navigation_buttons"]:
                labels = submenu.get(menu_type, {}).get("labels", [])
                for label_ii, label in enumerate(labels):
                    fields.append((menu_level, menu_type, label_ii, label))

        return fields

    @staticmethod
    def normalise_text(text):
        """
        Function which reduces text to the characters a search should compare,
        so that case, spaces, underscores and dashes cannot stop a field being
        found (i.e. "Station Name", "station_name" and "stationname" are equal).

        Parameters
        ----------
        text : str
            Text to normalise

        Returns
        -------
        str
            Text as lowercase letters and digits only
        """

        return re.sub(r"[^0-9a-z]", "", str(text).lower())

    @staticmethod
    def match_score(query, label, allow_fuzzy=True):
        """
        Function which scores how well a field label answers a search query,
        returning None when the label is not a match at all.

        Scored rather than simply matched so that results can be ordered by how
        well they answer the query, the closest first. Matching runs through
        progressively looser tests - the whole query as written, then its words in
        any order, then an approximate comparison which tolerates a typo - so an
        exact match is never pushed down the list by a fuzzy one.

        Parameters
        ----------
        query : str
            Text typed into the search box
        label : str
            Field label to test against
        allow_fuzzy : bool, optional
            Whether to fall as far as the approximate, typo-tolerant comparison -
            by far the most expensive test here, run once per label. Left False
            by field_labels() on its first pass over a list of labels, so
            it is only ever paid for on a second pass, over the whole list again,
            when that first, cheap pass matched nothing at all - see there.

        Returns
        -------
        float or None
            Score, where lower is a better match, or None if the label does not
            match the query
        """

        query_normalised = PopUpWindowSearch.normalise_text(query)
        label_normalised = PopUpWindowSearch.normalise_text(label)

        # an empty query matches everything, leaving the menu as it was
        if not query_normalised:
            return 0.0
        if not label_normalised:
            return None

        if label_normalised == query_normalised:
            return 0.0
        if label_normalised.startswith(query_normalised):
            return 0.1
        if query_normalised in label_normalised:
            # earlier in the label reads as the better match
            return 0.2 + (
                label_normalised.index(query_normalised) / len(label_normalised)
            )

        # every word of the query somewhere in the label, in any order, so that
        # "class area" finds "area_classification"
        query_words = [
            PopUpWindowSearch.normalise_text(word) for word in re.split(r"[\s_-]+", query.strip())
        ]
        query_words = [word for word in query_words if word]
        if len(query_words) > 1 and all(
            word in label_normalised for word in query_words
        ):
            return 0.5

        if not allow_fuzzy:
            return None

        # approximate match, for a mistyped or half-remembered field name. Held
        # back to longer queries, below which nearly everything looks similar to
        # everything else, and only ever used by field_labels() when the
        # query matches nothing as written
        if len(query_normalised) >= 5:
            ratio = SequenceMatcher(None, query_normalised, label_normalised).ratio()
            # also compared against the best window of the label the query could
            # sit in, so a typo still finds a long name the query is only part of
            window = len(query_normalised)
            for start in range(max(1, len(label_normalised) - window + 1)):
                ratio = max(
                    ratio,
                    SequenceMatcher(
                        None, query_normalised, label_normalised[start : start + window]
                    ).ratio(),
                )
            if ratio >= 0.75:
                return 1.0 + (1.0 - ratio)

        return None

    @staticmethod
    def field_labels(query, labels):
        """
        Function which picks the field labels answering a search query, ordered
        with the closest match first.

        Approximate matches are only ever offered when nothing matches the query
        as written: a typo should find the field it was meant to be, but should
        not pad a good set of results with loosely similar names.

        Run as two passes rather than one for exactly that reason, and so that
        the (by far the most expensive, a per-label loop of its own) approximate
        comparison is only ever paid for on the rare query that needs it - a
        field of many thousands of labels (e.g. every station name) otherwise
        lagged on every keystroke of an ordinary, plainly-matching query, since a
        single scoring pass ran the approximate comparison for every label that
        the cheap tests above it did not already match.

        Parameters
        ----------
        query : str
            Text typed into the search box
        labels : list
            Field labels to search through

        Returns
        -------
        list
            Indices of the matching labels, best match first
        """

        if not PopUpWindowSearch.normalise_text(query):
            return list(range(len(labels)))

        scored = [
            (score, label_ii)
            for label_ii, label in enumerate(labels)
            for score in [PopUpWindowSearch.match_score(query, label, allow_fuzzy=False)]
            if score is not None
        ]

        # nothing matched as written - worth the far more expensive approximate
        # comparison now, over the whole list again, as the only remaining option
        if not scored:
            scored = [
                (score, label_ii)
                for label_ii, label in enumerate(labels)
                for score in [PopUpWindowSearch.match_score(query, label, allow_fuzzy=True)]
                if score is not None
            ]

        return [label_ii for _, label_ii in sorted(scored)]
