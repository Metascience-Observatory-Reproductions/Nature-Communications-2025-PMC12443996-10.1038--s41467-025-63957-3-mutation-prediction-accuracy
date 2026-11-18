# Reproducing data in "Learning the cellular origins across cancers using single-cell chromatin landscapes" with a random number generator

**Summary**

- All 9,000 cells of Supplementary Data sheet `Sup11a` (9 columns x 1,000 rows: `x`, `y`, `std_resid`, `colors`, `predicted`, `parallel_upper`, `parallel_lower`, `Outlier_lower`, `Outlier_upper`) are reproduced by one short R program seeded with `set.seed(123)`: `x` and `y` are normal draws, `y` has 20 rows shifted by further draws, and every other column is computed from `x` and `y`.
- The paper's Supplementary Fig. 11a legend calls the plot a "Scatter plot comparing the average number of observed versus predicted mutations across all bins for a given SCOOP model". Neither the article nor that legend says the values are simulated or illustrative.
- Supporting observations: `y` ("Actual number of mutations") has negative values and no whole numbers; the "most-accurate" colour covers 50.4% of the rows, while the Methods define it as the "top 5th percentile".

## Paper

Bairakdar MD, Lee W, Giotti B, Kumar A, Stancl P, Wagenblast E, Hambardzumyan D, Polak P, Karlic R, Tsankov AM. "Learning the cellular origins across cancers using single-cell chromatin landscapes". *Nature Communications* 16, 8301 (2025). DOI: [10.1038/s41467-025-63957-3](https://doi.org/10.1038/s41467-025-63957-3). Europe PMC: [PMC12443996](https://europepmc.org/article/PMC/PMC12443996).

## Dataset

The values are in `41467_2025_63957_MOESM12_ESM.xlsx`, sheet `Sup11a` (the article's "Source Data 2" file, MOESM12). The Results say: "we quantified SCOOP’s prediction accuracy for the same 6 cancer types at the bin level, analyzing the bins for which mutations were well predicted by the model (defined as “most-accurate”), and those for which mutations were not well predicted (defined as “under-” or “over-predicted”; Supplementary Fig. 11a ; Methods)" (Results). The legend of Supplementary Figure 11 (Supplementary Information file, not in the article XML) reads: "a) Scatter plot comparing the average number of observed versus predicted mutations across all bins for a given SCOOP model. Bins are categorized into 4 categories (Methods) as summarized in the top left."

The Methods (Analysis of bin prediction accuracy, Bin categorization) define the categories from standardized residuals: "We defined bins corresponding to lowest standardized residuals (within the top 5th percentile) as the “most-accurate” regions. If the standard residual was greater than 2, we classified the bin as “under-predicted”". The data availability statement says: "All data supporting the findings of this study are available within the paper and its supplementary information files. Source data are provided with this paper." The sheet has no bin identifiers (checks.py item 5). `Nature-Communications-2025-PMC12443996-10.1038--s41467-025-63957-3-mutation-prediction-accuracy.csv` is a transcription of the sheet, cell strings unchanged (checks.py item 1).

## Finding

The R program below reproduces the sheet (`replay.R`; `replay.py` is the same in plain NumPy):

```r
set.seed(123)
x   <- rnorm(1000, 1000, 300)
y   <- 1.5 * x + rnorm(1000, 0, 200)
idx <- sample(1:1000, 20)
y[idx] <- y[idx] + rnorm(20, 0, 1500)
fit <- lm(y ~ x);  predicted <- fitted(fit);  s <- sd(residuals(fit))
std_resid <- residuals(fit) / s
# parallel_upper, parallel_lower = predicted +/- 0.5 * s;  Outlier_upper, Outlier_lower = predicted +/- 2 * s
# colors: "#D0587E" if std_resid > 2, "#4C62AB" if std_resid < -2, "#B4EEB4" if |std_resid| < 0.5, else "grey"
```

- `x` is `rnorm(1000, 1000, 300)` (stream positions 0-999) and the noise in `y` is `rnorm(1000, 0, 200)` (positions 1000-1999). The screen had found the `x` stream and, as linear maps of it, the five fitted columns; `y` and `std_resid` were not reported, because 20 of the `y` values are altered.
- The 20 altered rows are exactly the ones `sample(1:1000, 20)` returns next (sheet rows 2, 32, 65, 179, 235, 273, 309, 410, 435, 499, 524, 544, 650, 678, 702, 714, 840, 894, 924, 947), and the shift is `rnorm(20, 0, 1500)` in the order drawn. Together the two steps reproduce all 1,000 `y` values.
- `predicted` is the least-squares line of `y` on `x`; the bands are that line plus or minus 0.5 and 2 residual standard deviations. These columns are computed from the **published (shifted) `y`**, not from the unshifted one.
- The paper does not say that these values were simulated, drawn from a generator, or illustrative.
- Run `python replay.py`; it ends with `9000 of 9000 published cells reproduced from the seed-123 R stream`. `Rscript replay.R` prints the same line.

## Published vs generated values

Published (pub.) and generated (gen., rounded to the 15 digits printed in the sheet) for the first and last three rows. Row 2 is one of the 20 shifted rows. All 1,000 rows are in `compare.csv`.

<table>
<thead>
<tr><th rowspan="2">sheet row</th><th colspan="2">x</th><th colspan="2">y</th><th colspan="2">std_resid</th><th colspan="2">predicted</th><th colspan="2">parallel_upper</th><th colspan="2">parallel_lower</th><th colspan="2">Outlier_lower</th><th colspan="2">Outlier_upper</th><th colspan="2">colors</th></tr>
<tr><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th></tr>
</thead>
<tbody>
<tr><td>2</td><td>831.857306034336</td><td>831.857306034336</td><td>654.075240735271</td><td>654.075240735271</td><td>-2.09288674972112</td><td>-2.09288674972112</td><td>1247.14457463022</td><td>1247.14457463022</td><td>1388.83148959921</td><td>1388.83148959921</td><td>1105.45765966122</td><td>1105.45765966122</td><td>680.396914754237</td><td>680.396914754237</td><td>1813.8922345062</td><td>1813.8922345062</td><td>#4C62AB</td><td>#4C62AB</td></tr>
<tr><td>3</td><td>930.946753155016</td><td>930.946753155016</td><td>1188.42912097929</td><td>1188.42912097929</td><td>-0.759167928793307</td><td>-0.759167928793306</td><td>1403.55744452754</td><td>1403.55744452754</td><td>1545.24435949653</td><td>1545.24435949653</td><td>1261.87052955854</td><td>1261.87052955854</td><td>836.809784651556</td><td>836.809784651555</td><td>1970.30510440352</td><td>1970.30510440352</td><td>grey</td><td>grey</td></tr>
<tr><td>4</td><td>1467.61249424474</td><td>1467.61249424474</td><td>2197.82269325177</td><td>2197.82269325177</td><td>-0.186547168339588</td><td>-0.186547168339586</td><td>2250.68527880825</td><td>2250.68527880825</td><td>2392.37219377724</td><td>2392.37219377724</td><td>2108.99836383925</td><td>2108.99836383925</td><td>1683.93761893227</td><td>1683.93761893227</td><td>2817.43293868423</td><td>2817.43293868423</td><td>#B4EEB4</td><td>#B4EEB4</td></tr>
<tr><td colspan="19">&hellip; rows 5&ndash;998 in <code>compare.csv</code> &hellip;</td></tr>
<tr><td>999</td><td>594.669884289</td><td>594.669884289</td><td>947.494189840435</td><td>947.494189840435</td><td>0.263787187436561</td><td>0.263787187436561</td><td>872.743804247967</td><td>872.743804247967</td><td>1014.43071921696</td><td>1014.43071921696</td><td>731.056889278972</td><td>731.056889278972</td><td>305.996144371986</td><td>305.996144371986</td><td>1439.49146412395</td><td>1439.49146412395</td><td>#B4EEB4</td><td>#B4EEB4</td></tr>
<tr><td>1000</td><td>843.214990841225</td><td>843.214990841225</td><td>1372.19369070815</td><td>1372.19369070815</td><td>0.37802005314007</td><td>0.37802005314007</td><td>1265.07270045648</td><td>1265.07270045648</td><td>1406.75961542548</td><td>1406.75961542548</td><td>1123.38578548749</td><td>1123.38578548749</td><td>698.325040580503</td><td>698.325040580503</td><td>1831.82036033246</td><td>1831.82036033246</td><td>#B4EEB4</td><td>#B4EEB4</td></tr>
<tr><td>1001</td><td>925.24279667338</td><td>925.24279667338</td><td>1295.76708181473</td><td>1295.76708181473</td><td>-0.348608963657125</td><td>-0.348608963657125</td><td>1394.55373899696</td><td>1394.55373899696</td><td>1536.24065396596</td><td>1536.24065396596</td><td>1252.86682402797</td><td>1252.86682402797</td><td>827.806079120981</td><td>827.806079120981</td><td>1961.30139887294</td><td>1961.30139887294</td><td>#B4EEB4</td><td>#B4EEB4</td></tr>
</tbody>
</table>

## Supporting observations (`python checks.py`)

1. The transcription equals the workbook's stored cell strings: 0 of 8,000 numeric cells differ (needs `sources/`, not committed).
2. `predicted` is the least-squares line of the published `y` on the published `x`: y = -65.943674 + 1.578502 x.
3. `std_resid` equals residual / SD of the residuals (n-1 divisor, 283.373830); the band columns are exactly ±0.5 SD (141.686915) and ±2 SD (566.74766) around `predicted`.
4. The colour column is a function of `std_resid` in all 1,000 rows: 12 pink (> 2), 8 blue (< -2), 504 pale green (|.| < 0.5), 476 grey. The paper's Methods define "most-accurate" as the lowest standardized residuals "within the top 5th percentile"; pale green is 50.4% of the rows.
5. `x` ("Average prediction") runs 157.1-1972.3 and `y` ("Actual number of mutations") -532.0 to 4625.4. Neither column has a whole number in any row; `y` is negative in 5 rows (sheet rows 65, 592, 714, 894, 924). The sheet has no chromosome, position or bin-identifier column.
6. Of the 20 shifted rows, 15 have |std_resid| > 2; the other 5 rows with |std_resid| > 2 are not shifted.
7. The article text reports no summary statistic for this panel, so there is nothing else to recompute.
8. Agreement with the published digits (NumPy): `x`, `y`, `predicted`, `parallel_upper` and `Outlier_upper` are within half a unit of the 15th printed digit in all 1,000 rows; `std_resid` in 599 rows, `parallel_lower` in 999 and `Outlier_lower` in 982. The largest relative deviation of any cell is 2.8e-14.

## Not explained

- **Why the sheet holds these values.** The legend describes observed and predicted mutation counts per bin, yet the numbers equal a seeded generator's output. Possible neutral explanations: the panel is a schematic of the classification scheme built with generated data and presented under a data legend, or a placeholder was left in the source-data file. The paper says neither.
- **Last digits of the fitted columns.** A few fitted cells (mostly `std_resid`) differ from the printed 15th digit by a few units; this looks like floating-point noise in the linear solver, which differs between NumPy and the authors' software. `replay.py` and `replay.R` accept 1e-12 relative for these columns and require the 15-digit match only for `x` and `y`.
- **Other sheets.** The screen reported no other column of this workbook (`screen/screen_summary.txt`); sheets Sup11b-f were not examined by hand.

## Open checks

- Compare the points plotted in Supplementary Fig. 11a with this sheet numerically. The plotted panel (viewed only) has the same axis titles, a line with two parallel bands each side and coloured points above and below.
- Check the authors' code (https://github.com/TsankovLab/SCOOP, Zenodo 10.5281/zenodo.16753796), which was not consulted, for the generating script.

## Technical notes

- R's `set.seed(123)` scrambles the seed with the LCG `69069 * s + 1` into the Mersenne-Twister state; `unif_rand()` is a 32-bit word times 2.3283064365386963e-10. `rnorm` uses inversion: two words per normal, `u = int(2^27 * u1) + u2`, then Wichura's AS 241 `qnorm(u / 2^27)`. `replay.py` implements this with NumPy's `MT19937` and no R.
- `sample(1:1000, 20)` uses R >= 3.6 rejection sampling (`sample.kind = "Rejection"`): 10 random bits per draw, redrawn when >= the remaining count.
- 32-bit words consumed, in order (printed by `replay.py`): `rnorm(x)` 2000 (positions 0-1999), `rnorm(noise)` 2000, `sample` 22 (20 accepted draws and 2 rejected), `rnorm(shift)` 40. In the screen's labels this is `r_mt:normal:even`, seed 123; `x` is `1000 + 300 * z` at normal positions 0-999.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'x' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 1000, 300)` | 0–999 | 1000 of 1000 |
| F1B2 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'predicted' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 1512.55811845, 473.55053775)` | 0–999 | 1000 of 1000 |
| F1B3 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'parallel_upper' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 1654.24503342, 473.55053775)` | 0–999 | 1000 of 1000 |
| F1B4 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'parallel_lower' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 1370.871203481, 473.550537748)` | 0–999 | 1000 of 1000 |
| F1B5 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'Outlier_lower' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 945.810458574, 473.5505377485)` | 0–999 | 1000 of 1000 |
| F1B6 | 41467_2025_63957_MOESM12_ESM.xlsx [Sup11a], column 'Outlier_upper' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1000, 2079.30577833, 473.55053775)` | 0–999 | 1000 of 1000 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Nature-Communications-2025-PMC12443996-10.1038--s41467-025-63957-3-mutation-prediction-accuracy.csv` | sheet `Sup11a`, transcribed with the paper's column names |
| `replay.py` | regenerates every cell with NumPy only (R's generator reimplemented), writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks that need no generator |
| `compare.csv` | published, generated (exact) and diff for every cell |
| `screen/screen_summary.txt` | what the automated screen reported for this paper |
| `requirements.txt` | `numpy` |
| `sources/` | downloaded article files (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This project was funded by the Chan Zuckerberg Initiative (CZI) Data Insights Grant 2022-249299 to P.P., R.K., and A.M.T. This work was also supported in part by the Croatian National Science Foundation Project PREDI-COO (Project number: HRZZ IP-2019-04-9308) to P.S. and R.K and through the computational and data resources and staff expertise provided by Scientific Computing and Data at the Icahn School of Medicine at Mount Sinai and supported by the Clinical and Translational Science Awards (CTSA) grant UL1TR004419 from the National Center for Advancing Translational Sciences."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
