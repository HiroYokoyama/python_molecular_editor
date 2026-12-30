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
from io import BytesIO
from itertools import count
from typing import Iterator, List, Optional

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
    encoding fallbacks apply and each record keeps its data fields. A record
    RDKit rejects stays in the list with ``mol`` None, so indices match the
    file and the user can see that it was skipped.
    """
    # Trailing blank lines after the last "$$$$" would read as one more
    # (empty, unreadable) record.
    text = sdf_text.rstrip() + "\n"
    titles = _record_titles(text)
    records: List[SdfRecord] = []
    pairs = zip(_molecules(text, False), _molecules(text, True))
    for index, (raw, sanitized) in enumerate(pairs):
        mol = parse_with_dative({False: raw, True: sanitized}.get)
        if mol is not None:
            name = mol.GetProp("_Name").strip()
        else:
            # RDKit gives nothing back for a record it rejects; take the title
            # line from the text so the list still names it.
            name = titles[index] if index < len(titles) else ""
        records.append(SdfRecord(index=index, mol=mol, name=name))
    return records


def _molecules(sdf_text: str, sanitize: bool) -> Iterator[Optional[Chem.Mol]]:
    """The molecule of each record in file order, None where RDKit reads none."""
    supplier = Chem.ForwardSDMolSupplier(
        BytesIO(sdf_text.encode("utf-8")), sanitize=sanitize, removeHs=False
    )
    for number in count(1):
        try:
            yield next(supplier)
        except StopIteration:
            return
        except (RuntimeError, ValueError) as e:
            logging.warning("SDF record %d could not be read: %s", number, e)
            yield None


def _record_titles(sdf_text: str) -> List[str]:
    """First line (the title) of each "$$$$"-separated record, stripped."""
    titles: List[str] = []
    at_start = True
    for line in sdf_text.splitlines():
        if at_start:
            titles.append(line.strip())
            at_start = False
        if line.strip() == "$$$$":
            at_start = True
    return titles
