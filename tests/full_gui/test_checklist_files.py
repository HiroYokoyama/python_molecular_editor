# -*- coding: utf-8 -*-
"""Sections 6 to 9 of tests/MANUAL_CHECKLIST.md: files, analysis, settings."""

import re

import numpy as np
import pytest
from PySide6.QtCore import QPoint
from PySide6.QtGui import QColor, QDesktopServices, QImage
from PySide6.QtWidgets import (
    QColorDialog,
    QLabel,
    QLineEdit,
    QPushButton,
    QSlider,
    QTabWidget,
)
from rdkit import Chem

from gui_driver import LEFT, QTest

pytestmark = pytest.mark.full_gui

SERINE = Chem.CanonSmiles("N[C@@H](CO)C(=O)O")
ASPIRIN = Chem.CanonSmiles("CC(=O)Oc1ccccc1C(=O)O")
ASPIRIN_INCHI = "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"


# --- 6. Import -------------------------------------------------------------


@pytest.mark.parametrize(
    "entry, text", [("SMILES...", ASPIRIN), ("InChI...", ASPIRIN_INCHI)]
)
def test_text_import_draws_the_molecule(gui, entry, text):
    gui.answer_text(text)

    gui.menu("File", "Import", entry)

    assert gui.smiles_2d() == ASPIRIN


@pytest.mark.parametrize("suffix", ["mol", "sdf"])
def test_mol_and_sdf_import_keeps_the_stereocenter(gui, tmp_path, suffix):
    path = tmp_path / f"serine.{suffix}"
    mol = Chem.MolFromSmiles(SERINE)
    Chem.rdDepictor.Compute2DCoords(mol)
    block = Chem.MolToMolBlock(mol)
    path.write_text(block + ("$$$$\n" if suffix == "sdf" else ""))
    gui.answer_file(path)

    gui.menu("File", "Import", "MOL/SDF File...")

    assert gui.smiles_2d() == SERINE


@pytest.mark.parametrize(
    "suffix, entry",
    [
        ("mol", "3D MOL/SDF (3D View Only)..."),
        ("xyz", "3D XYZ (3D View Only)..."),
    ],
)
def test_3d_files_open_in_the_3d_view_only(gui, tmp_path, suffix, entry):
    gui.show_3d(SERINE)
    path = tmp_path / f"serine.{suffix}"
    write = Chem.MolToMolFile if suffix == "mol" else Chem.MolToXYZFile
    write(gui.mol, str(path))
    positions = gui.positions
    gui.window.state_manager.has_unsaved_changes = False
    gui.menu("File", "New", shortcut="Ctrl+N")
    assert gui.mol is None
    gui.answer_file(path)

    gui.menu("File", "Import", entry)

    assert not gui.data.atoms
    assert Chem.MolToSmiles(Chem.RemoveHs(gui.mol)) == SERINE
    np.testing.assert_allclose(gui.positions, positions, atol=1e-3)


# --- 6. Export -------------------------------------------------------------


def _assert_is_a_picture(path):
    image = QImage(str(path))
    assert image.width() > 50 and image.height() > 50
    colors = {
        image.pixel(x, y)
        for x in range(0, image.width(), 3)
        for y in range(0, image.height(), 3)
    }
    assert len(colors) > 5, "the picture is empty"


def test_2d_pictures(gui, tmp_path):
    gui.import_smiles(ASPIRIN)

    gui.answer_file(tmp_path / "drawing.png")
    gui.menu("File", "Export", "2D Formats", "PNG Image...")
    _assert_is_a_picture(tmp_path / "drawing.png")

    gui.answer_file(tmp_path / "drawing.svg")
    gui.menu("File", "Export", "2D Formats", "SVG Image...")
    svg = (tmp_path / "drawing.svg").read_text(encoding="utf-8")
    assert len(re.findall(r"<(?:path|polyline|polygon|line|text)\b", svg)) > 10


def test_3d_picture(gui, tmp_path):
    gui.show_3d(ASPIRIN)
    gui.answer_file(tmp_path / "view.png")

    gui.menu("File", "Export", "3D Formats", "PNG Image...")

    _assert_is_a_picture(tmp_path / "view.png")


def test_2d_mol_export(gui, tmp_path):
    gui.import_smiles(SERINE)
    path = tmp_path / "drawing.mol"
    gui.answer_file(path)

    gui.menu("File", "Export", "2D Formats", "MOL File...")

    assert Chem.MolToSmiles(Chem.MolFromMolFile(str(path))) == SERINE


def test_3d_mol_and_xyz_export(gui, tmp_path):
    gui.show_3d(SERINE)

    gui.answer_file(tmp_path / "structure.mol")
    gui.menu("File", "Export", "3D Formats", "MOL File...")
    written = Chem.MolFromMolFile(str(tmp_path / "structure.mol"))
    assert Chem.MolToSmiles(written) == SERINE

    gui.answer_file(tmp_path / "structure.xyz")
    gui.menu("File", "Export", "3D Formats", "XYZ File...")
    count, _title, *atoms = (tmp_path / "structure.xyz").read_text().splitlines()
    rows = [line.split() for line in atoms if line.strip()]
    assert int(count) == len(rows) == gui.mol.GetNumAtoms()
    assert [r[0] for r in rows] == [a.GetSymbol() for a in gui.mol.GetAtoms()]
    xyz = np.array([[float(v) for v in r[1:4]] for r in rows])
    np.testing.assert_allclose(xyz, gui.positions, atol=1e-3)


def test_stl_is_closed_and_obj_keeps_the_colors(gui, tmp_path):
    import pyvista as pv

    gui.show_3d(SERINE)

    gui.answer_file(tmp_path / "model.stl")
    gui.menu("File", "Export", "3D Formats", "STL File...")
    model = pv.read(str(tmp_path / "model.stl"))
    assert model.n_cells > 1000
    assert model.n_open_edges == 0

    gui.answer_file(tmp_path / "model.obj")
    gui.menu("File", "Export", "3D Formats", "OBJ/MTL (with colors)...")
    materials = (tmp_path / "model.mtl").read_text(encoding="utf-8")
    colors = set(re.findall(r"Kd ([\d. ]+)", materials))
    assert len(colors) >= 4, "C, H, N and O need a color each"


# --- 7. Analysis -----------------------------------------------------------


def test_analysis_values_and_copy_buttons(gui):
    gui.show_3d(ASPIRIN)

    def read(dialog):
        shown = [field.text() for field in dialog.findChildren(QLineEdit)]
        copied = []
        for button in dialog.findChildren(QPushButton):
            if button.text() == "Copy":
                QTest.mouseClick(button, LEFT)
                copied.append(gui.clipboard.text())
        return shown, copied

    shown, copied = gui.in_dialog(
        ("Analysis", "Show Analysis..."), "AnalysisWindow", read
    )

    assert sorted(copied) == sorted(shown)
    assert {ASPIRIN, ASPIRIN_INCHI, "C9H8O4", "63.60"} <= set(shown)
    assert any(value.startswith("180.1") for value in shown), "molecular weight"
    assert any(value.startswith("1.31") for value in shown), "LogP"


# --- 8. Settings -----------------------------------------------------------


def _settings_page(dialog, title):
    tabs = dialog.findChild(QTabWidget)
    index = next(i for i in range(tabs.count()) if tabs.tabText(i) == title)
    tabs.setCurrentIndex(index)
    return tabs.widget(index)


def _beside(page, label, widget_class):
    """The control in the row of a label."""

    def height(widget):
        return widget.mapTo(page, QPoint(0, widget.height() // 2)).y()

    text = next(w for w in page.findChildren(QLabel) if w.text() == label)
    return min(
        page.findChildren(widget_class), key=lambda w: abs(height(w) - height(text))
    )


def test_colors_are_applied(gui, monkeypatch):
    gui.show_3d("CCO")
    before = dict(gui.settings)
    plain = gui.picture()

    def recolor(dialog):
        for title, label, color in (
            ("2D Settings", "Background Color:", "#aa3300"),
            ("2D Settings", "Bond Color:", "#e0f0ff"),
            ("3D Scene", "Background Color:", "#e0f0ff"),
        ):
            monkeypatch.setattr(
                QColorDialog,
                "getColor",
                staticmethod(lambda *a, _color=color, **k: QColor(_color)),
            )
            page = _settings_page(dialog, title)
            QTest.mouseClick(_beside(page, label, QPushButton), LEFT)
        gui.press(dialog, "OK")

    gui.in_dialog(("Settings", "Settings..."), "SettingsDialog", recolor)

    changed = {k: v for k, v in gui.settings.items() if before.get(k) != v}
    assert changed == {
        "background_color_2d": "#aa3300",
        "bond_color_2d": "#e0f0ff",
        "background_color": "#e0f0ff",
    }
    assert np.abs(gui.picture() - plain).mean() > 5
    corner = gui.canvas.grab().toImage().pixelColor(5, 5)
    assert corner.name() == "#aa3300"


def test_lighting_is_applied(gui):
    gui.show_3d("CCO")
    before = dict(gui.settings)
    plain = gui.picture()

    def dim(dialog):
        page = _settings_page(dialog, "3D Scene")
        for label, share in (("Light Intensity:", 0.2), ("Shininess (Specular):", 0.9)):
            slider = _beside(page, label, QSlider)
            span = slider.maximum() - slider.minimum()
            slider.setValue(round(slider.minimum() + share * span))
        gui.press(dialog, "OK")

    gui.in_dialog(("Settings", "Settings..."), "SettingsDialog", dim)

    changed = {k for k, v in gui.settings.items() if before.get(k) != v}
    assert changed == {"light_intensity", "specular"}
    assert np.abs(gui.picture() - plain).mean() > 0.05


def test_reset_all_settings(gui):
    from moleditpy.utils.default_settings import DEFAULT_SETTINGS

    gui.settings.update(background_color="#102030", specular=0.9)

    gui.menu("Settings", "Reset All Settings")

    assert {k: gui.settings.get(k) for k in DEFAULT_SETTINGS} == DEFAULT_SETTINGS


# --- 9. Metadata -----------------------------------------------------------


def test_about_shows_version_and_license(gui):
    from moleditpy.utils.constants import VERSION

    text = gui.in_dialog(
        ("Help", "About"),
        "AboutDialog",
        lambda dialog: "\n".join(w.text() for w in dialog.findChildren(QLabel)),
    )

    assert f"MoleditPy Ver. {VERSION}\n" in text
    assert "LGPL-3.0-or-later" in text


@pytest.mark.parametrize(
    "entry, address",
    [
        ("GitHub", "https://github.com/HiroYokoyama/python_molecular_editor"),
        (
            "GitHub Wiki",
            "https://github.com/HiroYokoyama/python_molecular_editor/wiki",
        ),
        (
            "User Manual",
            "https://hiroyokoyama.github.io/python_molecular_editor/manual/manual",
        ),
    ],
)
def test_help_links(gui, monkeypatch, entry, address):
    opened = []
    monkeypatch.setattr(
        QDesktopServices,
        "openUrl",
        staticmethod(lambda url: opened.append(url.toString())),
    )

    gui.menu("Help", entry)

    assert opened == [address]
