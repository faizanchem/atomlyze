"""Dependency-free table exports (CSV and minimal XLSX); pure, no file I/O.

XLSX output is one or more worksheets in Office Open XML (ECMA-376) with inline
strings and numeric cells, written with the standard-library zipfile, as "header row,
units row, data rows" spreadsheets. Numbers are written with Python's shortest round-trip repr.
"""

import csv
import io
import zipfile
from collections.abc import Sequence
from math import isfinite
from xml.sax.saxutils import escape

Cell = str | int | float | None

_XML = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
_PKG = "http://schemas.openxmlformats.org/package/2006"
_DOC = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_SML = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_OFFICE = "application/vnd.openxmlformats-officedocument.spreadsheetml"
_ROOT_RELS = (
    f'{_XML}<Relationships xmlns="{_PKG}/relationships">'
    f'<Relationship Id="rId1" Type="{_DOC}/officeDocument" Target="xl/workbook.xml"/>'
    "</Relationships>")


def _column(index: int) -> str:
    name = ""
    index += 1
    while index:
        index, remainder = divmod(index - 1, 26)
        name = chr(65 + remainder) + name
    return name


def _cell(value: Cell, reference: str) -> str:
    if value is None:
        return ""
    if isinstance(value, bool) or not isinstance(value, int | float):
        text = escape(str(value)).replace("\n", "&#10;")
        return f'<c r="{reference}" t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'
    if not isfinite(value):
        raise ValueError("Non-finite values cannot be exported")
    return f'<c r="{reference}"><v>{value!r}</v></c>'


def xlsx_bytes(rows: Sequence[Sequence[Cell]], sheet: str = "Results") -> bytes:
    return workbook_bytes([(sheet, rows)])


def workbook_bytes(sheets: Sequence[tuple[str, Sequence[Sequence[Cell]]]]) -> bytes:
    """An XLSX workbook with one worksheet per (name, rows) pair, in order."""
    names = [name for name, _ in sheets]
    if not sheets or len({n.lower() for n in names}) != len(names) or any(
            not n or len(n) > 31 or any(c in n for c in '[]:*?/\\') for n in names):
        raise ValueError("Invalid worksheet name")
    numbers = range(1, len(sheets) + 1)
    content_types = (
        f'{_XML}<Types xmlns="{_PKG}/content-types">'
        f'<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.'
        'relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        f'<Override PartName="/xl/workbook.xml" ContentType="{_OFFICE}.sheet.main+xml"/>'
        + "".join(f'<Override PartName="/xl/worksheets/sheet{n}.xml" '
                  f'ContentType="{_OFFICE}.worksheet+xml"/>' for n in numbers)
        + "</Types>")
    workbook = (f'{_XML}<workbook xmlns="{_SML}" xmlns:r="{_DOC}"><sheets>'
                + "".join(f'<sheet name="{escape(name)}" sheetId="{n}" r:id="rId{n}"/>'
                          for n, name in zip(numbers, names, strict=True))
                + "</sheets></workbook>")
    workbook_rels = (f'{_XML}<Relationships xmlns="{_PKG}/relationships">'
                     + "".join(f'<Relationship Id="rId{n}" Type="{_DOC}/worksheet" '
                               f'Target="worksheets/sheet{n}.xml"/>' for n in numbers)
                     + "</Relationships>")
    parts = [("[Content_Types].xml", content_types), ("_rels/.rels", _ROOT_RELS),
             ("xl/workbook.xml", workbook), ("xl/_rels/workbook.xml.rels", workbook_rels)]
    for n, (_, rows) in zip(numbers, sheets, strict=True):
        body = "".join(
            f'<row r="{r}">' + "".join(_cell(v, f"{_column(c)}{r}") for c, v in enumerate(row))
            + "</row>" for r, row in enumerate(rows, 1))
        parts.append((f"xl/worksheets/sheet{n}.xml",
                      f'{_XML}<worksheet xmlns="{_SML}"><sheetData>{body}</sheetData></worksheet>'))
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, data in parts:
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, data)
    return buffer.getvalue()


def _csv_cell(value: Cell) -> str | int:
    if value is None:
        return ""
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, str) and value[:1] in _FORMULA_START:
        # Spreadsheet formula injection (CWE-1236): text such as a file name
        # starting with '=' is shown literally instead of being evaluated.
        return "'" + value
    return value


_FORMULA_START = ("=", "+", "-", "@", "\t", "\r")


def csv_text(rows: Sequence[Sequence[Cell]]) -> str:
    """RFC 4180-style CSV; numbers keep repr, text cells cannot start a formula."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    for row in rows:
        writer.writerow([_csv_cell(v) for v in row])
    return buffer.getvalue()


def unique_labels(stems: list[str]) -> list[str]:
    """Legend labels from file stems, made unique with ' (2)', ' (3)' …"""
    used: set[str] = set()
    result = []
    for stem in stems:
        base = stem or "series"
        label, n = base, 1
        while label in used:
            n += 1
            label = f"{base} ({n})"
        used.add(label)
        result.append(label)
    return result
