""" CheckDialog: dialog listing items to tick, with an OK button """

from PyQt5 import QtCore, QtWidgets

class CheckDialog(QtWidgets.QDialog):
    def __init__(self, items):
        super().__init__()

        self.setWindowTitle("Select Items")

        layout = QtWidgets.QVBoxLayout(self)

        self.list_widget = QtWidgets.QListWidget()

        # remove focus
        self.list_widget.setFocusPolicy(QtCore.Qt.NoFocus)

        for item_text in items:
            item = QtWidgets.QListWidgetItem(item_text)

            item.setFlags(item.flags() | QtCore.Qt.ItemIsUserCheckable)
            item.setCheckState(QtCore.Qt.Unchecked)

            self.list_widget.addItem(item)

        self.list_widget.itemClicked.connect(self.toggle_item)

        layout.addWidget(self.list_widget)

        button = QtWidgets.QPushButton("OK")
        button.clicked.connect(self.accept)
        layout.addWidget(button)

    def toggle_item(self, item):
        item.setCheckState(
            QtCore.Qt.Unchecked
            if item.checkState() == QtCore.Qt.Checked
            else QtCore.Qt.Checked
        )

    def get_checked_items(self):
        checked = []

        for i in range(self.list_widget.count()):
            item = self.list_widget.item(i)

            if item.checkState() == QtCore.Qt.Checked:
                checked.append(item.text())

        return checked
