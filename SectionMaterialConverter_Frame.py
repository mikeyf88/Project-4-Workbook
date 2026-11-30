#!/usr/bin/env python3
"""Load frame section and material properties from the supplied CSV tables."""

import csv
import os
import sys


def _table_path(path, default_name):
    return path or os.path.join(os.path.dirname(__file__), default_name)


def _read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as csv_file:
        return list(csv.DictReader(csv_file))


def _numeric(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def MaterialToEMod(material, material_file=None):
    """Return E in ksf; the materials CSV stores E in ksi."""
    value = _numeric(material)
    if value is not None:
        return value
    key = material.strip().casefold()
    rows = _read_rows(_table_path(material_file, "Material_Data.csv"))
    for row in rows:
        if row.get("Material", "").strip().casefold() == key:
            return float(row["E"]) * 144.0
    sys.exit(f"Invalid material prescribed: {material}")


def _find_section(section, section_file=None):
    key = section.strip().casefold().split(":")[-1]
    path = _table_path(section_file, "aisc_shapes_database_v16_0.csv")
    with open(path, newline="", encoding="utf-8-sig") as csv_file:
        rows = csv.reader(csv_file)
        headers = next(rows)
        # This AISC export repeats metric columns later in the header. Use the
        # first (imperial) occurrence of each field.
        indexes = {name: headers.index(name) for name in ("EDI_Std_Nomenclature", "AISC_Manual_Label", "A", "Ix")}
        for values in rows:
            names = (values[indexes["EDI_Std_Nomenclature"]], values[indexes["AISC_Manual_Label"]])
            if any(name.strip().casefold() == key for name in names):
                return {name: values[index] for name, index in indexes.items()}
    sys.exit(f"Invalid section prescribed: {section}")


def SectionToArea(section, section_file=None):
    value = _numeric(section.split(";")[0])
    if value is not None:
        return value
    row = _find_section(section, section_file)
    return float(row["A"]) / 144.0


def SectionToMomInertia(section, section_file=None):
    parts = section.split(";")
    value = _numeric(parts[1]) if len(parts) > 1 else None
    if value is not None:
        return value
    row = _find_section(section, section_file)
    return float(row["Ix"]) / (12.0 ** 4)
