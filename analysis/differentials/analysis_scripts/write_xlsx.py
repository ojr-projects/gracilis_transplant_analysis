"""Write the Supplementary Data File workbook from its per-sheet TSVs (env: xlsx_env.yml).

Standard library and openpyxl only. Text is always stored as text, so gene names cannot
become dates or formulas."""
import glob
import gzip
import os
import re

from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "plots_and_tables")
BOOK = os.path.join(OUT, "Supplementary_Data_File.xlsx")
NUMBER = re.compile(r"-?\d+(\.\d+)?(e[+-]?\d+)?", re.I)
# text columns that can look like numbers
TEXT = {"replicate", "original_file_stem", "eggnog_preferred_name", "eggnog_description", "pfam"}


def rows(path):
    with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="utf-8", newline="") as fh:
        for line in fh:
            yield line.rstrip("\n").split("\t")


def main():
    book, bold, shape = Workbook(write_only=True), Font(bold=True), {}
    for path in sorted(glob.glob(os.path.join(OUT, "Supplementary_Data_File", "*.tsv*"))):
        name = re.sub(r"^\d+_|\.tsv(\.gz)?$", "", os.path.basename(path))
        sheet = book.create_sheet(name)
        sheet.freeze_panes = "A2" if name in ("README", "Samples") else "B2"
        it = rows(path)
        head = next(it)
        for i, col in enumerate(head):
            letter = chr(65 + i) if i < 26 else "A" + chr(39 + i)
            width = {"description": 120, "item": 44, "eggnog_description": 50}.get(col, max(12, min(30, len(col) + 2)))
            sheet.column_dimensions[letter].width = width

        def text(v, font=None):
            cell = WriteOnlyCell(sheet, value=v)
            cell.data_type = "s"
            if font:
                cell.font = font
            if name == "README":
                cell.alignment = Alignment(wrap_text=True, vertical="top")
            return cell

        sheet.append([text(h, bold) for h in head])
        n = 1
        for r in it:
            if len(r) != len(head):
                raise SystemExit(f"{name}: row {n} has {len(r)} cells, header {len(head)}")
            out = []
            for col, v in zip(head, r):
                if v == "":
                    out.append(None)
                elif len(v) > 32767:
                    raise SystemExit(f"{name}: cell too long for Excel")
                elif col not in TEXT and NUMBER.fullmatch(v):
                    out.append(float(v) if re.search(r"[.e]", v, re.I) else int(v))
                elif v in ("True", "False"):
                    out.append(v == "True")
                else:
                    out.append(text(v) if v[0] in "=#" or name == "README" else v)
            sheet.append(out)
            n += 1
        shape[name] = (n, len(head))
    book.save(BOOK)
    # read back: same sheets and row counts
    check = load_workbook(BOOK, read_only=True)
    for name, (n, _) in shape.items():
        got = sum(1 for _ in check[name].iter_rows(values_only=True))
        if got != n:
            raise SystemExit(f"{name}: {got} rows read back, {n} written")
    print("wrote", BOOK, f"{os.path.getsize(BOOK) / 1e6:.1f} MB,", len(shape), "sheets")


if __name__ == "__main__":
    main()
