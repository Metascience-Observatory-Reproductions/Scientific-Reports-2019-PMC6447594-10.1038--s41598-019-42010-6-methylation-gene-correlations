"""Transcribe Supplementary Table S7 (and Table S5) from the supplementary PDF.

Reads sources/41598_2019_42010_MOESM1_ESM.pdf (the paper's Supplementary Information,
https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-019-42010-6/MediaObjects/41598_2019_42010_MOESM1_ESM.pdf)
and writes table_s7.csv and table_s5.csv with the paper's column names, keeping every row in
printed order, the page it is on and the printed cell text.
"""

import csv
import re
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "41598_2019_42010_MOESM1_ESM.pdf"

SITE = re.compile(r"^cg\d+'?$")
NUM = re.compile(r"^-?\d+\.\d+$")
PVAL = re.compile(r"^\d\.\d+[Ee]-\d+$")
ANNOT = {"promoter", "gene body", "Intergenic"}


def lines(page):
    return [t.strip() for t in page.get_text().split("\n") if t.strip()]


def parse(tokens, width):
    rows, i = [], 0
    while i + width <= len(tokens):
        t = tokens[i:i + width]
        ok = SITE.match(t[0]) and NUM.match(t[2]) and PVAL.match(t[3])
        if width == 5:
            ok = ok and t[4] in ANNOT
        if ok:
            rows.append(t)
            i += width
        else:
            i += 1
    return rows


doc = fitz.open(PDF)

# Table S7: pages 4-13
s7 = []
for pno in range(3, 13):
    for t in parse(lines(doc[pno]), 5):
        s7.append([pno + 1] + t)
with open(HERE / "table_s7.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["row", "page", "DNA methylation site", "Gene", "PCC", "P-value", "Annotation"])
    for k, r in enumerate(s7, 1):
        w.writerow([k] + r)

# Table S5: page 3
s5 = parse(lines(doc[2]), 4)
with open(HERE / "table_s5.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["row", "DNA methylation site", "Gene", "PCC", "P-value"])
    for k, r in enumerate(s5, 1):
        w.writerow([k] + r)

print(f"Table S7: {len(s7)} rows; Table S5: {len(s5)} rows")
