"""Regenerate the PCC column of Supplementary Table S7, rows 81-389, from MATLAB's default
random stream (Mersenne Twister, seed 5489) and compare every cell with the published table.

MATLAB's rand() doubles equal NumPy's RandomState(5489).random_sample(), so this needs only
NumPy. Recipe: pcc = -(999 + ceil(4001 * rand)) / 10000, i.e. -randi([1000 5000]) / 10000,
a value on -0.1000 ... -0.5000 in steps of 0.0001. The table's rows take 13 consecutive runs of
draws from the first 753 draws of the stream.

Writes compare.csv and exits non-zero unless every one of the 309 rows equals the generated
value exactly, or equals it with the opposite sign (61 rows are printed as positive values).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# (first table row, last table row, first draw, last draw); rows are 1-based rows of Table S7
# in printed order, draws are 0-based positions in the stream.
BLOCKS = [
    (81, 85, 400, 404),
    (86, 121, 418, 453),
    (122, 128, 508, 514),
    (129, 164, 454, 489),
    (165, 171, 519, 525),
    (172, 189, 490, 507),
    (190, 214, 544, 568),
    (215, 300, 580, 665),
    (301, 336, 670, 705),
    (337, 343, 746, 752),
    (344, 363, 706, 725),
    (364, 381, 706, 723),
    (382, 389, 726, 733),
]

# MATLAB: rng('default'); u = rand(753, 1);
u = np.random.RandomState(5489).random_sample(753)
x = 999 + np.ceil(4001 * u)          # randi([1000 5000]): integers 1000-5000
pcc = -x / 10000                     # generated PCC, -0.1000 to -0.5000

table = list(csv.DictReader(open(HERE / "table_s7.csv", encoding="utf-8")))

out = []
n_same = n_flip = n_bad = 0
for r0, r1, k0, k1 in BLOCKS:
    assert r1 - r0 == k1 - k0
    for j in range(r1 - r0 + 1):
        row = table[r0 - 1 + j]
        assert int(row["row"]) == r0 + j
        k = k0 + j
        pub = float(row["PCC"])
        gen = float(pcc[k])
        if pub == round(gen, 4):
            sign = "same"
            n_same += 1
        elif pub == -round(gen, 4):
            sign = "opposite"
            n_flip += 1
        else:
            sign = "MISMATCH"
            n_bad += 1
        d = pub - gen
        out.append({
            "row": row["row"],
            "page": row["page"],
            "DNA methylation site": row["DNA methylation site"],
            "Gene": row["Gene"],
            "draw": k,
            "u": repr(float(u[k])),
            "PCC_published": row["PCC"],
            "PCC_generated": repr(gen),
            "PCC_diff": "0" if d == 0 else f"{d:.2e}",
            "sign": sign,
        })

out.sort(key=lambda r: int(r["row"]))
with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

n = len(out)
print("Supplementary Table S7, PCC column, rows 81-389")
print("generator: MATLAB rng('default') = Mersenne Twister seed 5489; pcc = -(999 + ceil(4001*rand))/10000")
print(f"{len(BLOCKS)} runs of draws within draws 400-752; compare.csv written")
print(f"equal including sign:       {n_same}")
print(f"equal with opposite sign:   {n_flip}")
print(f"not equal:                  {n_bad}")
print(f"{n_same + n_flip} of {n} published PCC values (rows 81-389) equal a generated value in magnitude.")
sys.exit(0 if n_bad == 0 and n == 309 else 1)
