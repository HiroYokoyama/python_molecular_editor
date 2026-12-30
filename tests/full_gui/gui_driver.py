# -*- coding: utf-8 -*-
"""Mouse, keyboard, menus and dialogs for the full-GUI tier.

Everything a test does with a `GuiDriver` goes through the widgets a user
touches. Three things are not real, because a CI runner cannot promise them:
the pointer position and the held buttons, which Qt reads from the system, are
those of the last event sent here; and shortcuts are checked on their menu
entry, since they need an active window and xvfb has no window manager.
"""

import numpy as np
from PySide6.QtCore import QEvent, QObject, QMimeData, QPoint, QPointF, QTimer, Qt
from PySide6.QtCore import Signal
from PySide6.QtGui import (
    QCursor,
    QGuiApplication,
    QKeySequence,
    QMouseEvent,
    QWheelEvent,
)
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QInputDialog,
    QPushButton,
    QToolButton,
)
from rdkit import Chem
from rdkit.Chem import AllChem

LEFT = Qt.MouseButton.LeftButton
RIGHT = Qt.MouseButton.RightButton
NO_BUTTON = Qt.MouseButton.NoButton
NO_MODIFIER = Qt.KeyboardModifier.NoModifier


class LocalClipboard(QObject):
    """A clipboard inside the process: the system's can be locked or shared."""

    dataChanged = Signal()

    def __init__(self):
        super().__init__()
        self._mime = QMimeData()

    def mimeData(self, *_args):
        return self._mime

    def setMimeData(self, mime, *_args):
        self._mime = mime
        self.dataChanged.emit()

    def text(self, *_args):
        return self._mime.text()

    def setText(self, text, *_args):
        mime = QMimeData()
        mime.setText(text)
        self.setMimeData(mime)


class GuiDriver:
    """Drives one shown MainWindow."""

    def __init__(self, window, qtbot, monkeypatch, clipboard):
        self.window = window
        self.qtbot = qtbot
        self.clipboard = clipboard
        self._monkeypatch = monkeypatch
        self._pointer = QPoint(0, 0)
        self._buttons = NO_BUTTON
        self._modifiers = NO_MODIFIER
        monkeypatch.setattr(
            QCursor, "pos", staticmethod(lambda *a: QPoint(self._pointer))
        )
        for cls in (QApplication, QGuiApplication):
            monkeypatch.setattr(
                cls, "mouseButtons", staticmethod(lambda: self._buttons)
            )
            monkeypatch.setattr(
                cls, "keyboardModifiers", staticmethod(lambda: self._modifiers)
            )

    # --- what the window holds -------------------------------------------

    @property
    def data(self):
        return self.window.state_manager.data

    @property
    def scene(self):
        return self.window.init_manager.scene

    @property
    def canvas(self):
        return self.window.init_manager.view_2d.viewport()

    @property
    def settings(self):
        return self.window.init_manager.settings

    @property
    def mol(self):
        return self.window.view_3d_manager.current_mol

    @property
    def conformer(self):
        return self.mol.GetConformer()

    @property
    def positions(self):
        return np.array(self.conformer.GetPositions())

    @property
    def plotter(self):
        return self.window.view_3d_manager.plotter

    def symbols(self):
        return [atom["symbol"] for atom in self.data.atoms.values()]

    def smiles_2d(self):
        """SMILES of the drawing, with the configuration its wedges show."""
        mol = Chem.MolFromMolBlock(self.data.to_mol_block())
        return Chem.MolToSmiles(mol)

    # --- events ----------------------------------------------------------

    def _mouse(self, widget, kind, pos, button, held, modifiers):
        pos = QPointF(pos)
        self._pointer = widget.mapToGlobal(pos.toPoint())
        self._buttons, self._modifiers = held, modifiers
        event = QMouseEvent(kind, pos, QPointF(self._pointer), button, held, modifiers)
        QApplication.sendEvent(widget, event)
        QApplication.processEvents()

    def hover(self, widget, pos):
        self._mouse(
            widget, QEvent.Type.MouseMove, pos, NO_BUTTON, NO_BUTTON, NO_MODIFIER
        )

    def click(self, widget, pos, button=LEFT, modifiers=NO_MODIFIER):
        self.hover(widget, pos)
        press, release = QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease
        self._mouse(widget, press, pos, button, button, modifiers)
        self._mouse(widget, release, pos, button, NO_BUTTON, modifiers)
        self._modifiers = NO_MODIFIER

    def drag(self, widget, start, end, modifiers=NO_MODIFIER, steps=8):
        start, end = QPointF(start), QPointF(end)
        self.hover(widget, start)
        press, release = QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease
        self._mouse(widget, press, start, LEFT, LEFT, modifiers)
        for k in range(1, steps + 1):
            pos = start + (end - start) * k / steps
            self._mouse(widget, QEvent.Type.MouseMove, pos, NO_BUTTON, LEFT, modifiers)
        self._mouse(widget, release, end, LEFT, NO_BUTTON, modifiers)
        self._modifiers = NO_MODIFIER

    def wheel(self, widget, delta):
        center = widget.rect().center()
        QApplication.sendEvent(
            widget,
            QWheelEvent(
                QPointF(center),
                QPointF(widget.mapToGlobal(center)),
                QPoint(0, 0),
                QPoint(0, delta),
                NO_BUTTON,
                NO_MODIFIER,
                Qt.ScrollPhase.NoScrollPhase,
                False,
            ),
        )

    def key(self, key):
        """Press a key on the 2D canvas, at the place hovered last."""
        QTest.keyClick(self.window.init_manager.view_2d, key)

    def settle(self):
        """Let the work run that the application has queued until now.

        An import, for one, fits the drawing to the view that way, so places on
        the canvas are not final before.
        """
        done = []
        QTimer.singleShot(0, lambda: done.append(True))
        self.qtbot.waitUntil(lambda: bool(done), timeout=10000)

    # --- toolbar, menus, dialogs -----------------------------------------

    def tool(self, mode):
        """Click the toolbar button of a drawing mode."""
        action = self.window.init_manager.mode_actions[mode]
        self._click_button_of(action)
        assert action.isChecked(), f"the button of {mode} did not stay pressed"

    def _click_button_of(self, action):
        button = next(
            b
            for b in self.window.findChildren(QToolButton)
            if b.defaultAction() is action and b.isVisible()
        )
        QTest.mouseClick(button, LEFT)

    def toggle_3d_select(self):
        self._click_button_of(self.window.init_manager.measurement_action)

    def toggle_3d_drag(self):
        self._click_button_of(self.window.init_manager.edit_3d_action)

    def action(self, *path):
        actions = self.window.menuBar().actions()
        found = None
        for title in path:
            found = next(a for a in actions if a.text().replace("&", "") == title)
            actions = found.menu().actions() if found.menu() else []
        return found

    def menu(self, *path, shortcut=None):
        """Trigger a menu entry, and check that it has the *shortcut*."""
        action = self.action(*path)
        if shortcut is not None:
            assert QKeySequence(shortcut) in action.shortcuts(), path
        assert action.isEnabled(), f"{path} is greyed out"
        action.trigger()

    def press(self, parent, text):
        button = next(
            b
            for b in parent.findChildren(QPushButton)
            if b.text() == text and b.isVisible()
        )
        assert button.isEnabled(), f"{text!r} is greyed out"
        QTest.mouseClick(button, LEFT)

    @staticmethod
    def type_into(field, text):
        field.setFocus()
        field.selectAll()
        QTest.keyClicks(field, text)

    def in_dialog(self, path, class_name, work):
        """Open a dialog by its menu entry, run ``work(dialog)`` and close it.

        A modal dialog keeps the menu entry from returning, so the work starts
        from a timer, which runs in the dialog's own event loop as well.
        """
        outcome = {}
        timer = QTimer()

        def attempt():
            dialog = next(
                (
                    w
                    for w in QApplication.topLevelWidgets()
                    if type(w).__name__ == class_name and w.isVisible()
                ),
                None,
            )
            if dialog is None:
                return
            timer.stop()
            try:
                outcome["result"] = work(dialog)
            except Exception as e:  # raised again outside the event loop
                outcome["error"] = e
            finally:
                if dialog.isVisible():
                    dialog.close()

        timer.timeout.connect(attempt)
        timer.start(50)
        try:
            self.menu(*path)
            self.qtbot.waitUntil(lambda: bool(outcome), timeout=30000)
        finally:
            timer.stop()
        if "error" in outcome:
            raise outcome["error"]
        return outcome["result"]

    def answer_text(self, text):
        self._monkeypatch.setattr(
            QInputDialog, "getText", staticmethod(lambda *a, **k: (text, True))
        )

    def answer_file(self, path):
        for name in ("getOpenFileName", "getSaveFileName"):
            self._monkeypatch.setattr(
                QFileDialog, name, staticmethod(lambda *a, **k: (str(path), ""))
            )

    # --- 2D canvas -------------------------------------------------------

    def import_smiles(self, smiles):
        self.answer_text(smiles)
        self.menu("File", "Import", "SMILES...")
        self.settle()

    def spot(self, x, y):
        """A place on the canvas, from its middle."""
        return QPointF(self.canvas.rect().center()) + QPointF(x, y)

    def at_atom(self, atom_id):
        view = self.window.init_manager.view_2d
        return QPointF(view.mapFromScene(self.scene.atom_items[atom_id].pos()))

    def at_bond(self, key):
        return (self.at_atom(key[0]) + self.at_atom(key[1])) / 2

    def click_atom(self, atom_id, button=LEFT, modifiers=NO_MODIFIER):
        self.click(self.canvas, self.at_atom(atom_id), button, modifiers)

    def bond(self, a, b):
        """The record of the bond between two atoms, whichever way it is kept."""
        bonds = self.data.bonds
        return bonds[(a, b)] if (a, b) in bonds else bonds[(b, a)]

    # --- 3D view ---------------------------------------------------------

    def show_3d(self, smiles):
        """Put a molecule with fixed coordinates into the 3D view."""
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
        AllChem.MMFFOptimizeMolecule(mol)
        self.window.set_current_molecule(mol)
        self.window.view_3d_manager.draw_molecule_3d(mol)
        self.window.ui_manager.enable_3d_features(True)
        self.window.state_manager.push_undo_state()
        self.plotter.view_isometric()
        self.plotter.reset_camera()
        self.plotter.render()

    def picture(self):
        """The rendered 3D view."""
        self.plotter.render()
        return np.asarray(self.plotter.screenshot(return_img=True)).astype(int)

    def on_screen(self, index):
        """Where an atom of the 3D view is drawn, in widget pixels."""
        renderer = self.plotter.renderer
        renderer.SetWorldPoint(*self.positions[index], 1)
        renderer.WorldToDisplay()
        x, y, _depth = renderer.GetDisplayPoint()
        ratio = self.plotter.devicePixelRatioF()
        return QPointF(x / ratio, self.plotter.height() - 1 - y / ratio)

    def pickable(self):
        """The atoms that a click on their middle would take."""
        from moleditpy.ui.custom_interactor_style import pick_atom_index_from_screen

        renderer = self.plotter.renderer
        found = []
        for i, position in enumerate(self.positions):
            renderer.SetWorldPoint(*position, 1)
            renderer.WorldToDisplay()
            x, y, _depth = renderer.GetDisplayPoint()
            hit = pick_atom_index_from_screen(
                self.window.view_3d_manager, (int(x), int(y)), self.mol
            )
            if hit == i:
                found.append(i)
        return found
