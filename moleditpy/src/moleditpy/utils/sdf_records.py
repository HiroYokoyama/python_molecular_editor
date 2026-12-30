#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MoleditPy — A Python-based molecular editing software

Author: Hiromichi Yokoyama
License: LGPL-3.0-or-later
Repo: https://github.com/HiroYokoyama/python_molecular_editor
DOI: 10.5281/zenodo.17268532
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from functools import partial
from io import BytesIO
from typing import List, Optional

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from ..core.dative_bond import parse_with_dative


@dataclass(frozen=True)
class SdfRecord:
    """One record of an SDF file; ``mol`` is None when RDKit cannot read it."""

    index: int
    mol: Optional[Chem.Mol]
    name: str

    @property
    def readable(self) -> bool:
        """Whether RDKit could build a molecule from this record."""
        return self.mol is not None

    @property
    def formula(self) -> str:
        """Molecular formula, or an empty string for an unreadable record."""
        if self.mol is None:
            return ""
        try:
            return str(CalcMolFormula(self.mol))
        except (RuntimeError, ValueError):
            return ""

    @property
    def num_atoms(self) -> int:
        """Atom count including explicit hydrogens, 0 when unreadable."""
        return 0 if self.mol is None else int(self.mol.GetNumAtoms())

    def display_name(self) -> str:
        """The record's title line, or a numbered placeholder when it is blank."""
        return self.name or f"Molecule {self.index + 1}"


def read_sdf_records(sdf_text: str) -> List[SdfRecord]:
    """Parse every record of already-decoded SDF text, in file order.

    The text is fed to RDKit as a stream rather than a path, so the caller's
    encoding fallbacks apply and each record keeps its data fields. Every record
    is read on its own: RDKit takes an empty or cut-off one for the end of the
    file. A record RDKit rejects stays in the list with ``mol`` None, so indices
    match the file and the user can see that it was skipped.
    """
    records: List[SdfRecord] = []
    for index, text in enumerate(_split_records(sdf_text)):
        mol = parse_with_dative(partial(_molecule, text))
        if mol is not None:
            name = mol.GetProp("_Name").strip()
        else:
            # RDKit gives nothing back for a record it rejects; take the title
            # line from the text so the list still names it.
            name = text.split("\n", 1)[0].strip()
            logging.warning("SDF record %d could not be read", index + 1)
        records.append(SdfRecord(index=index, mol=mol, name=name))
    return records


def _molecule(record: str, sanitize: bool) -> Optional[Chem.Mol]:
    """The molecule of the text of one record, None where RDKit reads none."""
    supplier = Chem.ForwardSDMolSupplier(
        BytesIO(record.encode("utf-8")), sanitize=sanitize, removeHs=False
    )
    try:
        return next(supplier, None)
    except (RuntimeError, ValueError) as e:
        logging.debug("SDF record not read: %s", e)
        return None


def _split_records(sdf_text: str) -> List[str]:
    """The text of each record, without the "$$$$" line that ends it.

    More may follow on that line. It ends no record as a title, or with more on
    it in the value of a data field, such as a price class "$$$$1".
    """
    records: List[str] = []
    lines: List[str] = []
    in_value = False
    # Blank lines after the last "$$$$" are no record.
    text = sdf_text.rstrip()
    for line in text.split("\n") if text else []:
        separator = line.startswith("$$$$") and lines and not in_value
        if separator or line.rstrip() == "$$$$":
            records.append("\n".join(lines) + "\n")
            lines, in_value = [], False
        else:
            lines.append(line)
            # From the header of the field, "> <NAME>", to the next blank line
            in_value = line.startswith(">") or (in_value and bool(line.strip()))
    if lines:
        records.append("\n".join(lines) + "\n")
    return records
