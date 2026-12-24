"""Consistency checks on Supplementary Tables S5 and S7 that need no random-number generator
(except observation 8, which searches the default MATLAB stream for the P-value column).

Reads table_s5.csv, table_s7.csv (transcribed by transcribe_table_s7.py) and compare.csv
(written by replay.py). Run replay.py first.
"""

import csv
import collections
from pathlib import Path

import numpy as np
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
np.seterr(divide="ignore")
s5 = list(csv.DictReader(open(HERE / "table_s5.csv", encoding="utf-8")))
s7 = list(csv.DictReader(open(HERE / "table_s7.csv", encoding="utf-8")))
cmp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
pcc = np.array([float(r["PCC"]) for r in s7])
pv = np.array([float(r["P-value"]) for r in s7])


def p_of(r, n):
    """Two-sided P-value of a Pearson correlation r with n samples (t test, n - 2 df)."""
    df = n - 2
    t = abs(r) * np.sqrt(df / (1 - r * r))
    return 2 * stats.t.sf(t, df)


def implied_n(r, p):
    """Sample size at which correlation r has two-sided P-value p."""
    return optimize.brentq(lambda n: np.log(p_of(r, n)) - np.log(p), 4, 1e7)


print("1. Table S7 rows 1-20 repeat Table S5.")
same = sum(1 for a, b in zip(s5[:20], s7[:20])
           if (a["DNA methylation site"], a["Gene"], a["PCC"], a["P-value"].lower())
           == (b["DNA methylation site"], b["Gene"], b["PCC"], b["P-value"].lower()))
print(f"   {same} of the first 20 rows of S7 equal rows 1-20 of S5 (site, gene, PCC, P-value).")
print(f"   S5 rows 21-22 ({s5[20]['DNA methylation site']}, {s5[21]['DNA methylation site']}, both RAB25) "
      f"are not in S7: {not any(r['DNA methylation site'] in (s5[20]['DNA methylation site'], s5[21]['DNA methylation site']) for r in s7)}.")
print(f"   Table S7 has {len(s7)} rows; the paper refers to '389 paths'.")

print("2. Sample size implied by each row's PCC and P-value (two-sided t test of a Pearson r).")
groups = {"rows 1-20 (= Table S5)": range(0, 20), "rows 21-80": range(20, 80), "rows 81-389": range(80, 389)}
for name, idx in groups.items():
    ns = np.array([implied_n(pcc[i], pv[i]) for i in idx])
    print(f"   {name}: implied n from {ns.min():.0f} to {ns.max():.0f} (median {np.median(ns):.0f})")
ns5 = np.array([implied_n(float(r["PCC"]), float(r["P-value"])) for r in s5])
print(f"   Table S5 (22 rows): implied n from {ns5.min():.0f} to {ns5.max():.0f}; "
      f"{int(np.sum(np.round(ns5) == 584))} of 22 rows give n = 584.")
nall = np.array([implied_n(pcc[i], pv[i]) for i in range(389)])
for name, idx in groups.items():
    k = sum(570 <= nall[i] <= 600 for i in idx)
    print(f"   {name}: {k} of {len(idx)} rows imply a sample size between 570 and 600")

print("3. Ordering of PCC and P-value (with one sample size, a larger |PCC| has a smaller P-value).")
for name, idx in groups.items():
    idx = list(idx)
    tau = stats.kendalltau(np.abs(pcc[idx]), -np.log10(pv[idx])).statistic
    print(f"   {name}: Kendall tau between |PCC| and -log10(P) = {tau:.2f}")
for site in ("cg26021627", "cg23022999", "cg06388544"):
    r = next(r for r in s7 if r["DNA methylation site"] == site)
    print(f"   row {r['row']}: {site} {r['Gene']} PCC {r['PCC']}, P-value {r['P-value']}")

print("4. Range and sign of the PCC column.")
a = np.abs(pcc)
print(f"   rows 81-389: |PCC| from {a[80:].min():.4f} to {a[80:].max():.4f}; "
      f"{int((pcc[80:] < 0).sum())} negative, {int((pcc[80:] > 0).sum())} positive")
print(f"   rows 21-80: |PCC| from {a[20:80].min():.4f} to {a[20:80].max():.4f}; "
      f"values above 0.5000: {sorted(float(x) for x in pcc[20:80] if abs(x) > 0.5)}")
print(f"   rows 1-20: PCC from {pcc[:20].min():.4f} to {pcc[:20].max():.4f}, all negative: {bool((pcc[:20] < 0).all())}")
sign = collections.Counter(r["sign"] for r in cmp)
print(f"   compare.csv: {sign['same']} rows printed with the generated (negative) sign, "
      f"{sign['opposite']} printed as positive values")

print("5. Stream positions used by rows 81-389 (0-based draws).")
draws = [int(r["draw"]) for r in cmp]
c = collections.Counter(draws)
used = sorted(c)
print(f"   {len(draws)} rows use {len(used)} distinct draws between {min(used)} and {max(used)}")
twice = sorted(k for k, v in c.items() if v > 1)
print(f"   draws used by two rows: {twice[0]}-{twice[-1]} ({len(twice)} draws)")
rows_by_draw = collections.defaultdict(list)
for r in cmp:
    rows_by_draw[int(r["draw"])].append(r)
flips = sum(1 for k in twice if rows_by_draw[k][0]["PCC_published"] != rows_by_draw[k][1]["PCC_published"])
print(f"   of these {len(twice)} pairs, {flips} are printed with opposite signs in the two rows")
first = rows_by_draw[twice[0]]
print(f"   e.g. draw {twice[0]}: row {first[0]['row']} {first[0]['DNA methylation site']} {first[0]['Gene']} "
      f"{first[0]['PCC_published']} and row {first[1]['row']} {first[1]['DNA methylation site']} "
      f"{first[1]['Gene']} {first[1]['PCC_published']}")
gaps, prev = [], None
for k in range(min(used), max(used) + 1):
    if k not in c:
        if prev is not None and prev[1] == k - 1:
            prev[1] = k
        else:
            prev = [k, k]
            gaps.append(prev)
print(f"   draws in that range used by no row: {', '.join(f'{g0}-{g1}' for g0, g1 in gaps)} "
      f"({sum(g1 - g0 + 1 for g0, g1 in gaps)} draws); draws 0-{min(used) - 1} are used by no row")

print("6. Repeated P-values in Table S7.")
byp = collections.defaultdict(list)
for r in s7:
    byp[r["P-value"]].append(int(r["row"]))
rep = [v for v in byp.values() if len(v) > 1]
print(f"   {len(rep)} P-values are printed twice: rows {'; '.join(' and '.join(map(str, v)) for v in rep)}")

print("7. P-value column: distribution.")
mant = np.array([float(r["P-value"].lower().split("e")[0]) for r in s7])
expo = np.array([int(r["P-value"].lower().split("e")[1]) for r in s7])
print(f"   mantissa {mant.min():.2f}-{mant.max():.2f}, exponent {expo.min()} to {expo.max()}; "
      f"exponents per decade (-4..-9, -10..-19, -20..-29, -30..-39, -40..-50): "
      f"{[int(((expo <= -lo) & (expo >= -hi)).sum()) for lo, hi in ((4, 9), (10, 19), (20, 29), (30, 39), (40, 50))]}")

print("8. P-value column against the default MATLAB stream (first 200,000 draws).")
u = np.random.RandomState(5489).random_sample(200_000)
L = 6
win = np.lib.stride_tricks.sliding_window_view
for name, g, target in [
    ("exponent = -randi([4 50])", 3 + np.ceil(47 * u), -expo[80:]),
    ("mantissa = round(1 + 9*rand, 2)", np.round(1 + 9 * u, 2), mant[80:]),
    ("mantissa = randi([100 999])/100", (99 + np.ceil(900 * u)) / 100, mant[80:]),
]:
    W = win(g, L)
    hits = 0
    for i in range(len(target) - L + 1):
        if np.any(np.all(np.abs(W - target[i:i + L]) < 1e-9, axis=1)):
            hits += 1
    print(f"   {name}: runs of {L} consecutive rows (rows 81-389) found in the stream: {hits}")

print("9. Printed precision of the PCC column.")
short = [r for r in s7 if len(r["PCC"].lstrip("-").split(".")[1]) == 3]
zero4 = [r for r in s7 if len(r["PCC"].lstrip("-").split(".")[1]) == 4 and r["PCC"].endswith("0")]
print(f"   {len(zero4)} values are printed with 4 decimals ending in 0; {len(short)} are printed with 3 decimals: "
      + ", ".join(f"row {r['row']} {r['PCC']}" for r in short))

print("10. Rows 1-80 against the recipe -(999 + ceil(4001*rand))/10000 (first 200,000 draws, either sign).")
gen = (999 + np.ceil(4001 * u)).astype(int)
where = collections.defaultdict(set)
for k, v in enumerate(gen):
    where[v].add(k)
mag = np.rint(np.abs(pcc) * 1e4).astype(int)


def longest_run(lo, hi):
    """Longest run of consecutive table rows lo..hi-1 (0-based) equal to consecutive draws."""
    best, best_at = 0, None
    run = {}   # draw position -> run length ending at the previous row
    for i in range(lo, hi):
        new = {}
        for k in where.get(mag[i], ()):
            new[k] = run.get(k - 1, 0) + 1
            if new[k] > best:
                best, best_at = new[k], (i + 1 - new[k] + 1, k - new[k] + 1)
        run = new
    return best, best_at


for name, lo, hi in (("rows 1-20", 0, 20), ("rows 21-80", 20, 80), ("rows 81-389", 80, 389)):
    b, at = longest_run(lo, hi)
    print(f"   {name}: longest run of consecutive rows equal to consecutive draws: {b} "
          f"(starting at row {at[0]}, draw {at[1]})" if at else f"   {name}: none")

print("11. Signs of rows 215-300 against thresholds on the seed-5489 stream (first 1,000,000 draws).")
s = pcc[214:300] > 0
U = np.random.RandomState(5489).random_sample(1_000_000)
W = np.lib.stride_tricks.sliding_window_view(U, len(s))
sep_hi = np.where(s, -np.inf, W).max(1) < np.where(s, W, np.inf).min(1)
sep_lo = np.where(s, W, -np.inf).max(1) < np.where(s, np.inf, W).min(1)
print(f"   {int(s.sum())} positive rows of 86; windows of 86 draws in which one threshold separates "
      f"the positive rows from the negative ones: {int(sep_hi.sum() + sep_lo.sum())}")

print("12. The automated screen's replay kit (rngdetect_replay_kit/) against this repository.")
kit = list(csv.DictReader(open(HERE / "rngdetect_replay_kit" / "compare.csv", encoding="utf-8")))
ours_u = np.array([float(r["u"]) for r in cmp])
agree = 0
for k in kit:
    uk = (-0.0999 - float(k["generated"])) / 0.4001      # the kit's map: value = -0.0999 - 0.4001*u
    j = np.flatnonzero(np.abs(ours_u - uk) < 1e-9)
    if any(float(cmp[i]["PCC_published"]) == float(k["published"]) for i in j):
        agree += 1
print(f"   {agree} of {len(kit)} kit values ({sum(k['claimed'] == '1' for k in kit)} claimed) equal the published "
      f"value of a row of compare.csv that uses the same draw")
