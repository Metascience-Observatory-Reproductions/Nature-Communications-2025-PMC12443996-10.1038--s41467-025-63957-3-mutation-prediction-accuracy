"""Consistency checks on the published sheet Sup11a that need no random-number generator.
Run:  python checks.py
"""
import csv
import glob
import os
import re
import zipfile

import numpy as np

path = [p for p in glob.glob("*.csv") if p != "compare.csv"][0]
with open(path, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
col = lambda c: np.array([float(r[c]) for r in rows])
x, y, sr, pred = col("x"), col("y"), col("std_resid"), col("predicted")
pu, pl, ol, ou = col("parallel_upper"), col("parallel_lower"), col("Outlier_lower"), col("Outlier_upper")
colors = np.array([r["colors"] for r in rows])
n = len(rows)
print(f"sheet Sup11a: {n} rows, columns {', '.join(rows[0].keys())}")

# 1. the transcription equals the workbook's stored cell strings (needs sources/, which is not committed)
xl = "sources/41467_2025_63957_MOESM12_ESM.xlsx"
if os.path.exists(xl):
    z = zipfile.ZipFile(xl)
    sheet = z.read("xl/worksheets/sheet14.xml").decode()
    vals = re.findall(r'<c r="([A-I])(\d+)"[^>]*?><v>([^<]*)</v>', sheet)
    num = {(c, int(r)): v for c, r, v in vals}
    mism = 0
    for i, r in enumerate(rows):
        for c, name in zip("ABCEFGHI", ["x", "y", "std_resid", "predicted", "parallel_upper", "parallel_lower",
                                         "Outlier_lower", "Outlier_upper"]):
            mism += num.get((c, i + 2)) != r[name]
    print(f"1. transcription vs workbook xml (sheet14.xml): {mism} of {8 * n} numeric cells differ")
else:
    print("1. (skipped: sources/41467_2025_63957_MOESM12_ESM.xlsx not present)")

# 2. predicted is the least-squares line of y on x
b, a = np.polyfit(x, y, 1)
print(f"2. least-squares line of the published y on the published x: y = {a:.6f} + {b:.6f} x; "
      f"max |predicted - fitted| = {np.abs(pred - (a + b * x)).max():.2e}")

# 3. std_resid and the bands are the residual and its standard deviation
res = y - pred
s = res.std(ddof=1)
print(f"3. SD of the residuals y - predicted (n-1 divisor) = {s:.9f}; max |std_resid - residual/SD| = "
      f"{np.abs(sr - res / s).max():.2e}")
print(f"   parallel_upper - predicted = {np.unique(np.round(pu - pred, 6))} (0.5 SD = {0.5 * s:.6f}); "
      f"predicted - parallel_lower = {np.unique(np.round(pred - pl, 6))}")
print(f"   predicted - Outlier_lower = {np.unique(np.round(pred - ol, 5))}, Outlier_upper - predicted = "
      f"{np.unique(np.round(ou - pred, 5))} (2 SD = {2 * s:.5f})")

# 4. colour rule
rule = np.where(sr > 2, "#D0587E", np.where(sr < -2, "#4C62AB", np.where(np.abs(sr) < 0.5, "#B4EEB4", "grey")))
print(f"4. colour = f(std_resid): {int((rule == colors).sum())} of {n} rows follow "
      f"'> 2 pink, < -2 blue, |.| < 0.5 pale green, else grey'")
for c, nm in (("#B4EEB4", "pale green"), ("grey", "grey"), ("#D0587E", "pink (> 2)"), ("#4C62AB", "blue (< -2)")):
    print(f"   {nm}: {int((colors == c).sum())} rows")
print(f"   largest |std_resid| among pale green rows {np.abs(sr[colors == '#B4EEB4']).max():.4f}, "
      f"smallest among grey rows {np.abs(sr[colors == 'grey']).min():.4f}")
print(f"   Methods: 'most-accurate' = lowest standardized residuals 'within the top 5th percentile'; "
      f"pale green is {100 * (colors == '#B4EEB4').mean():.1f}% of the rows")

# 5. what the columns look like as measurements
print(f"5. x ('Average prediction'): min {x.min():.1f}, max {x.max():.1f}, mean {x.mean():.2f}, SD {x.std(ddof=1):.2f}; "
      f"integers: {int((x == np.round(x)).sum())} of {n}")
print(f"   y ('Actual number of mutations'): min {y.min():.1f}, max {y.max():.1f}; negative values: {int((y < 0).sum())}; "
      f"integers: {int((y == np.round(y)).sum())} of {n}")
print(f"   y < 0 rows (sheet row, y): " + ", ".join(f"{i + 2}: {y[i]:.2f}" for i in np.where(y < 0)[0]))

# 6. no bin identifiers
print("6. columns that could identify a genomic bin (chromosome, start, end, bin id): "
      f"{[c for c in rows[0] if re.search('chr|start|end|bin|pos', c, re.I)]}")

# 7. the paper's text reports no statistic derived from this sheet
print("7. the article text gives no mean, SD, test statistic or p-value for panel a, so there is nothing "
      "else to recompute")

# 8. how closely the regenerated columns agree with the published ones (compare.csv, written by replay.py)
if os.path.exists("compare.csv"):
    with open("compare.csv", newline="", encoding="utf-8") as f:
        cmp_rows = list(csv.DictReader(f))
    print("8. published - generated, from compare.csv (1000 rows each):")
    for c in ("x", "y", "std_resid", "predicted", "parallel_upper", "parallel_lower", "Outlier_lower", "Outlier_upper"):
        d = np.array([float(r[c + "_diff"]) for r in cmp_rows])
        p = np.array([float(r[c + "_published"]) for r in cmp_rows])
        print(f"   {c}: largest |diff| {np.abs(d).max():.1e}, largest relative |diff| "
              f"{(np.abs(d) / np.maximum(np.abs(p), 1)).max():.1e}, rows with diff exactly 0: {int((d == 0).sum())}; "
              f"rows within half a unit of the 15th digit (+4 ulp): "
              f"{int((np.abs(d) <= 0.5 * 10.0 ** (np.floor(np.log10(np.abs(p))) - 14) + 4 * 2.2e-16 * np.abs(p)).sum())}")
    shifted = [int(r["sheet_row"]) for r in cmp_rows if r["y_shifted_by_rnorm"] == "1"]
    cs = np.array([r["colors_published"] for r in cmp_rows])
    sh = np.array([r["y_shifted_by_rnorm"] == "1" for r in cmp_rows])
    sr_all = np.array([float(r["std_resid_published"]) for r in cmp_rows])
    print(f"   the 20 rows whose y includes the sample()/rnorm(20, 0, 1500) shift: {int(sh.sum())}; of them "
          f"{int((np.abs(sr_all[sh]) > 2).sum())} have |std_resid| > 2; rows with |std_resid| > 2 that are not shifted: "
          f"{int((np.abs(sr_all[~sh]) > 2).sum())}")
