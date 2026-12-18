#!/usr/bin/env python3
"""Write data files (TSV or CSV) into one Excel workbook: a contents sheet, then one sheet per file
with the table's title and caption above its data. Works for any delimited text file; nothing here
is specific to the Duplo paper.

    # sheets named after the files; optional title/caption from <file>.caption.txt (first line =
    # title, the rest = caption)
    python3 experiments/common/export_xlsx.py --out tables.xlsx results/a.tsv results/b.csv

    # or a manifest (TSV with a header) naming each sheet:
    #   file  sheet  title  caption  header_rows
    # file is relative to the manifest; header_rows is a comma-separated list of 1-based data rows
    # to set in bold (default 1, the column header; empty for none)
    python3 experiments/common/export_xlsx.py --out tables.xlsx --manifest tables/manifest.tsv \
        --workbook-title "Additional file 2: Supplementary Tables" --notes tables/notes.txt

A data cell written as **text** is set in bold (used for the best value in a column). Cells that
read as numbers ("0.950", "27,305.2", "12%" stays text) are stored as numbers with the same number
of decimals shown, so the sheet sorts and computes; everything else is stored as text.

Also importable: write_workbook(out, sheets, workbook_title=None, notes=None) with sheets a list of
dicts {"sheet", "title", "caption", "rows" (list of lists of str), "header_rows" (set of 1-based)}.
"""
import argparse
import csv
import os
import re
import sys

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

NUM = re.compile(r"^[+-]?(\d{1,3}(,\d{3})+|\d+)(\.\d+)?$")
BOLD = re.compile(r"^\*\*(.*)\*\*$", re.S)
MAX_SHEET = 31                               # Excel's limit on sheet-name length
BAD_SHEET = re.compile(r"[\[\]:*?/\\]")      # characters Excel forbids in sheet names


def cell_value(text):
    """(value, number_format or None) for one cell's text."""
    t = text.strip()
    if NUM.match(t):
        plain = t.replace(",", "")
        dec = len(plain.split(".")[1]) if "." in plain else 0
        thousands = "#,##0" if "," in t else "0"
        fmt = thousands + ("." + "0" * dec if dec else "")
        return (float(plain) if dec else int(plain)), fmt
    return t, None


def read_rows(path):
    """Rows of a TSV/CSV file as lists of strings (delimiter from the extension, else sniffed)."""
    ext = os.path.splitext(path)[1].lower()
    with open(path, newline="") as fh:
        if ext in (".tsv", ".tab", ".txt"):
            delim = "\t"
        elif ext == ".csv":
            delim = ","
        else:
            delim = csv.Sniffer().sniff(fh.read(4096)).delimiter
            fh.seek(0)
        return [row for row in csv.reader(fh, delimiter=delim)]


def sheet_name(name, used):
    base = BAD_SHEET.sub("_", name)[:MAX_SHEET] or "Sheet"
    out, i = base, 2
    while out.lower() in used:
        suffix = f" ({i})"
        out, i = base[:MAX_SHEET - len(suffix)] + suffix, i + 1
    used.add(out.lower())
    return out


def write_sheet(ws, title, caption, rows, header_rows):
    width = max((len(r) for r in rows), default=1)
    r0 = 1
    if title:
        ws.cell(row=r0, column=1, value=title).font = Font(bold=True, size=12)
        r0 += 1
    if caption:
        c = ws.cell(row=r0, column=1, value=caption)
        c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.merge_cells(start_row=r0, start_column=1, end_row=r0, end_column=max(width, 8))
        # a merged cell does not grow with its text: size the row from the caption's length
        chars_per_line = max(60, 12 * max(width, 8))
        ws.row_dimensions[r0].height = 15 * (len(caption) // chars_per_line + 1)
        r0 += 1
    if title or caption:
        r0 += 1                                   # blank row before the data
    first_data = r0
    widths = [0] * width
    for i, row in enumerate(rows, start=1):
        for j, text in enumerate(row, start=1):
            m = BOLD.match(text.strip())
            bold = bool(m) or i in header_rows
            value, fmt = cell_value(m.group(1) if m else text)
            c = ws.cell(row=r0, column=j, value=value if value != "" else None)
            if fmt:
                c.number_format = fmt
            if bold:
                c.font = Font(bold=True)
            widths[j - 1] = max(widths[j - 1], len(str(text)))
        r0 += 1
    for j, w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(j)].width = min(max(8, w + 2), 60)
    top = 0                                       # freeze below the header block at the top only
    while top + 1 in header_rows:
        top += 1
    if top:
        ws.freeze_panes = ws.cell(row=first_data + top, column=1)


def write_workbook(out, sheets, workbook_title=None, notes=None):
    """sheets: list of dicts with sheet, title, caption, rows, header_rows (see module docstring)."""
    wb = Workbook()
    toc = wb.active
    toc.title = "Contents"
    used = {"contents"}
    r = 1
    if workbook_title:
        toc.cell(row=r, column=1, value=workbook_title).font = Font(bold=True, size=13)
        r += 2
    for line in (notes or []):
        toc.cell(row=r, column=1, value=line).alignment = Alignment(wrap_text=True, vertical="top")
        toc.merge_cells(start_row=r, start_column=1, end_row=r, end_column=2)
        toc.row_dimensions[r].height = 15 * (len(line) // 110 + 1)
        r += 1
    if notes:
        r += 1
    for j, h in enumerate(("Sheet", "Title"), start=1):
        toc.cell(row=r, column=j, value=h).font = Font(bold=True)
    r += 1
    for s in sheets:
        name = sheet_name(s["sheet"], used)
        ws = wb.create_sheet(name)
        write_sheet(ws, s.get("title", ""), s.get("caption", ""), s["rows"], set(s.get("header_rows", {1})))
        c = toc.cell(row=r, column=1, value=name)
        c.hyperlink = f"#'{name}'!A1"
        c.font = Font(color="0563C1", underline="single")
        toc.cell(row=r, column=2, value=s.get("title", "")).alignment = Alignment(wrap_text=True)
        r += 1
    toc.column_dimensions["A"].width = 14
    toc.column_dimensions["B"].width = 110
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    wb.save(out)


def parse_header_rows(v):
    v = (v or "").strip()
    return {int(x) for x in v.split(",") if x.strip()} if v else set()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="workbook to write (.xlsx)")
    ap.add_argument("--manifest", help="TSV: file, sheet, title, caption, header_rows")
    ap.add_argument("--workbook-title", help="first line of the contents sheet")
    ap.add_argument("--notes", help="text file; each paragraph becomes a note on the contents sheet")
    ap.add_argument("files", nargs="*", help="data files, when no manifest is given")
    a = ap.parse_args()
    sheets = []
    if a.manifest:
        base = os.path.dirname(os.path.abspath(a.manifest))
        with open(a.manifest, newline="") as fh:
            for m in csv.DictReader(fh, delimiter="\t"):
                path = m["file"] if os.path.isabs(m["file"]) else os.path.join(base, m["file"])
                sheets.append({"sheet": m.get("sheet") or os.path.splitext(os.path.basename(path))[0],
                               "title": m.get("title", ""), "caption": m.get("caption", ""),
                               "rows": read_rows(path),
                               "header_rows": parse_header_rows(m.get("header_rows", "1"))})
    for path in a.files:
        title = caption = ""
        cap = path + ".caption.txt"
        if os.path.isfile(cap):
            lines = open(cap).read().strip().split("\n", 1)
            title, caption = lines[0].strip(), (lines[1].strip() if len(lines) > 1 else "")
        sheets.append({"sheet": os.path.splitext(os.path.basename(path))[0], "title": title,
                       "caption": caption, "rows": read_rows(path), "header_rows": {1}})
    if not sheets:
        sys.exit("nothing to write: give data files or --manifest")
    notes = None
    if a.notes:
        notes = [p.replace("\n", " ").strip() for p in open(a.notes).read().split("\n\n") if p.strip()]
    write_workbook(a.out, sheets, a.workbook_title, notes)
    print(f"wrote {a.out}: {len(sheets)} sheet(s)")


if __name__ == "__main__":
    main()
