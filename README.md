# Reproducing data in "A Network-guided Association Mapping Approach from DNA Methylation to Disease" with a random number generator

**Summary**

- 309 of the 389 values in the PCC column of Supplementary Table S7 (rows 81–389) equal, to all
  printed decimals (four, or three for 5 values whose fourth decimal is zero), the numbers `-randi([1000 5000])/10000` drawn from MATLAB's default
  random stream (Mersenne Twister, seed 5489), draws 400–752. 248 match including the sign; 61
  are printed as positive values with the generated magnitude.
- The table presents these values as Pearson correlations between DNA methylation sites and gene
  expression in the TCGA ovarian cancer samples. The paper does not say they were simulated.
- The table's own P-values do not fit its PCCs: for rows 81–389 the rank correlation between
  |PCC| and −log10(P) is −0.01, and the sample sizes the rows imply run from 73 to 16,012. Rows
  1–20, which repeat Supplementary Table S5 and are not generated, all imply about 584 samples.
- The table reuses 18 draws (706–723) for a second set of rows, so 18 sites of OSBP, EPB42,
  MLLT4 and BLVRA carry the same PCC magnitudes as 18 sites of PDXK, ZNF787, LOXL1, ARPC5L and
  OSBP.

**Paper.** Lin Yuan and De-Shuang Huang. "A Network-guided Association Mapping Approach from DNA
Methylation to Disease." *Scientific Reports* 9, 5601 (2019).
[doi:10.1038/s41598-019-42010-6](https://doi.org/10.1038/s41598-019-42010-6) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC6447594).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the paper's Supplementary Information PDF,
   `41598_2019_42010_MOESM1_ESM.pdf`, from the article page
   ([doi:10.1038/s41598-019-42010-6](https://doi.org/10.1038/s41598-019-42010-6), section
   "Supplementary information"). Table S7, "PCCs and P-values between methylation sites and
   genes", runs from page 4 to page 13 and has 389 rows. The matched values are the `PCC` column
   of rows 81–389, from site cg16612699 (MGST3, page 6) to cg26113512 (TCN1, page 13).
   `table_s7.csv` in this repository is a transcription of the whole table (every row and
   column, with its page), so you can check it against the PDF.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Scientific-Reports-2019-PMC6447594-10.1038--s41598-019-42010-6-methylation-gene-correlations.git
   cd Scientific-Reports-2019-PMC6447594-10.1038--s41598-019-42010-6-methylation-gene-correlations
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy
   versions and whose `random_sample()` doubles are the same as MATLAB's `rand` after
   `rng('default')`. The MATLAB version of the replay runs in MATLAB or in GNU Octave.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Supplementary Table S7, PCC column, rows 81-389
   generator: MATLAB rng('default') = Mersenne Twister seed 5489; pcc = -(999 + ceil(4001*rand))/10000
   13 runs of draws within draws 400-752; compare.csv written
   equal including sign:       248
   equal with opposite sign:   61
   not equal:                  0
   309 of 309 published PCC values (rows 81-389) equal a generated value in magnitude.
   ```
   Success is the last line `309 of 309 ...` and exit status 0. The script writes `compare.csv`,
   with the published value, the generated value and their difference for every row.
5. **Check it by hand, without this repository's code.** Paste into a Python session:
   ```python
   import numpy as np
   u = np.random.RandomState(5489).random_sample(753)  # MATLAB rng('default'); rand
   pcc = -(999 + np.ceil(4001 * u)) / 10000             # -randi([1000 5000])/10000
   print(pcc[400:405])   # Table S7 rows 81-85
   print(pcc[418:423])   # Table S7 rows 86-90
   ```
   It prints
   ```
   [-0.2691 -0.1377 -0.3394 -0.2884 -0.3784]
   [-0.1422 -0.3444 -0.4115 -0.2694 -0.1363]
   ```
   The published PCCs on page 6 of the supplement are:

   | row | site | gene | published PCC |
   |---|---|---|---|
   | 81 | cg16612699 | MGST3 | −0.2691 |
   | 82 | cg02712878 | MGST3 | −0.1377 |
   | 83 | cg20053158 | TRHR | −0.3394 |
   | 84 | cg03001305 | TRHR | −0.2884 |
   | 85 | cg18396533 | TRHR | −0.3784 |
   | 86 | cg19576304 | TRHR | 0.1422 |
   | 87 | cg16107172 | SAC3D1 | −0.3444 |
   | 88 | cg16001913 | SAC3D1 | −0.4115 |
   | 89 | cg23973000 | SAC3D1 | 0.2694 |
   | 90 | cg21432954 | SH3BGRL3 | −0.1363 |
6. **MATLAB / Octave.** `octave --no-gui replay.m` (or `replay` in MATLAB) prints as its last
   line `309 of 309 published PCC values (rows 81-389) equal a generated value in magnitude in
   MATLAB/Octave.`

## Table

Supplementary Table S7 has five columns: "DNA methylation site", "Gene", "PCC", "P-value" and
"Annotation", and 389 rows. Its caption is "PCCs and P-values between methylation sites and
genes."

What the paper says about it (section "Application to ovarian cancer data" of the Results):

> We used Pearson correlation coefficient (PCC) to calculate correlation coefficients of DNA
> methylation sites and genes in disease samples.

> The PCCs and corresponding P-values from 389 paths provided in Supplementary Table S7.

The data are described in "Performance comparison on ovarian cancer data": "We applied NAMDD,
NsRRR-Logisitc and PCLOGIT to the TCGA ovarian cancer data, containing measurement profiles of
both DNA methylation and gene expression for 592 samples." The Data Availability statement
reads "The software of NAMDD is available at https://github.com/nathanyl/NAMDD." That
repository holds the NAMDD MATLAB code and four simulated datasets
(`NAMDDdataset_GitHub.zip`, "Sample200_300_30" to "Sample1100_300_30"); it contains no ovarian
cancer data and no code that computes or writes a PCC table.

The paper's statements about simulation concern the synthetic benchmark datasets of Figures 3–6
and Supplementary Tables S1–S2 ("We generated eight kinds of simulation datasets with different
sample sizes"). None of them refers to the ovarian cancer correlations.

## Finding

The PCC column of rows 81–389 is written by this MATLAB program, run in a fresh session:

```matlab
% Supplementary Table S7, column "PCC", rows 81-389
rng('default');                        % MATLAB start-up state: Mersenne Twister, seed 5489
u = rand(753, 1);                      % draws 0-752 (MATLAB indices 1-753)
r = -(999 + ceil(4001 * u)) / 10000;   % = -randi([1000 5000])/10000, from -0.1000 to -0.5000

pcc = zeros(389, 1);                   % one value per table row
pcc(81:85)   = r(401:405);             % rows 81-85:   draws 400-404
pcc(86:121)  = r(419:454);             % rows 86-121:  draws 418-453
pcc(122:128) = r(509:515);             % rows 122-128: draws 508-514
pcc(129:164) = r(455:490);             % rows 129-164: draws 454-489
pcc(165:171) = r(520:526);             % rows 165-171: draws 519-525
pcc(172:189) = r(491:508);             % rows 172-189: draws 490-507
pcc(190:214) = r(545:569);             % rows 190-214: draws 544-568
pcc(215:300) = r(581:666);             % rows 215-300: draws 580-665
pcc(301:336) = r(671:706);             % rows 301-336: draws 670-705
pcc(337:343) = r(747:753);             % rows 337-343: draws 746-752
pcc(344:363) = r(707:726);             % rows 344-363: draws 706-725
pcc(364:381) = r(707:724);             % rows 364-381: draws 706-723 again
pcc(382:389) = r(727:734);             % rows 382-389: draws 726-733

% the 61 rows printed as positive values
plus_rows = [86 89 93 100 131 168 175 190 194 198 201 206 211 213 219 222 226 229 230 233 ...
             236 240 241 247 252 253 257 259 263 264 268 270 275 276 281 286 287 292 293 299 ...
             304 307 309 314 316 322 332 335 336 339 342 343 345 355 361 366 367 380 381 386 387];
pcc(plus_rows) = -pcc(plus_rows);

fprintf('%.4f\n', pcc(81:389));        % the PCC column, rows 81-389
```

- **Distribution.** Every generated value is a negative multiple of 0.0001 between −0.1000 and
  −0.5000, uniform over the 4,001 possible values. The 309 published values have |PCC| from
  0.1002 to 0.4998.
- **Stream positions.** The rows use 13 runs of consecutive draws, all inside draws 400–752 of
  one stream (0-based). Within each run, consecutive table rows take consecutive draws. The runs
  appear in the table in another order than in the stream: rows 122–128 (draws 508–514) sit
  between rows 86–121 (draws 418–453) and rows 129–164 (draws 454–489), for example.
- **Repeated draws.** Rows 364–381 take draws 706–723, the same draws as rows 344–361.
- **Signs.** The generated values are all negative. 61 rows print the same magnitude as a
  positive value; the program above lists them. No search here found a generator rule for which rows are
  positive (see "Not explained").
- **Printed precision.** Five values with a final zero are printed with three decimals
  (row 140 −0.343, row 144 −0.467, row 148 −0.215, row 184 −0.448, row 188 −0.476); the program
  prints them as −0.3430 and so on. They are the same numbers.
- The paper does not say that any value in Table S7 was simulated.

See "How to reproduce" for running and checking it.

## Published vs generated values

The first and last row of each run, built from `compare.csv`. "Generated" is the value from the
stream before the sign of the listed rows is changed, printed to four decimals; `compare.csv`
has all 309 rows, the uniform draw `u`, the exact generated value and the difference.

<table>
  <thead>
    <tr><th rowspan="2">row</th><th rowspan="2">page</th><th rowspan="2">DNA methylation site</th><th rowspan="2">Gene</th><th rowspan="2">draw</th><th colspan="2">PCC</th></tr>
    <tr><th>published</th><th>generated</th></tr>
  </thead>
  <tbody>
    <tr><td>81</td><td>6</td><td>cg16612699</td><td>MGST3</td><td>400</td><td align="right">-0.2691</td><td align="right">-0.2691</td></tr>
    <tr><td>85</td><td>6</td><td>cg18396533</td><td>TRHR</td><td>404</td><td align="right">-0.3784</td><td align="right">-0.3784</td></tr>
    <tr><td>86</td><td>6</td><td>cg19576304</td><td>TRHR</td><td>418</td><td align="right">0.1422</td><td align="right">-0.1422</td></tr>
    <tr><td>121</td><td>7</td><td>cg13885201</td><td>KLF7</td><td>453</td><td align="right">-0.2697</td><td align="right">-0.2697</td></tr>
    <tr><td>122</td><td>7</td><td>cg19646028</td><td>KLF7</td><td>508</td><td align="right">-0.2918</td><td align="right">-0.2918</td></tr>
    <tr><td>128</td><td>7</td><td>cg00546491</td><td>BLZF1</td><td>514</td><td align="right">-0.3090</td><td align="right">-0.3090</td></tr>
    <tr><td>129</td><td>7</td><td>cg04376617</td><td>BLZF1</td><td>454</td><td align="right">-0.2844</td><td align="right">-0.2844</td></tr>
    <tr><td>164</td><td>8</td><td>cg20895877</td><td>PRKCSH</td><td>489</td><td align="right">-0.2801</td><td align="right">-0.2801</td></tr>
    <tr><td>165</td><td>8</td><td>cg05483509</td><td>PRKCSH</td><td>519</td><td align="right">-0.1254</td><td align="right">-0.1254</td></tr>
    <tr><td>171</td><td>8</td><td>cg10523019</td><td>ARSB</td><td>525</td><td align="right">-0.4088</td><td align="right">-0.4088</td></tr>
    <tr><td>172</td><td>8</td><td>cg14948436</td><td>ARSB</td><td>490</td><td align="right">-0.2835</td><td align="right">-0.2835</td></tr>
    <tr><td>189</td><td>8</td><td>cg27022827</td><td>UPF3B</td><td>507</td><td align="right">-0.3582</td><td align="right">-0.3582</td></tr>
    <tr><td>190</td><td>8</td><td>cg07221454</td><td>UPF3B</td><td>544</td><td align="right">0.1177</td><td align="right">-0.1177</td></tr>
    <tr><td>214</td><td>9</td><td>cg21375825</td><td>TIMM8A</td><td>568</td><td align="right">-0.2509</td><td align="right">-0.2509</td></tr>
    <tr><td>215</td><td>9</td><td>cg02085507</td><td>TIMM8A</td><td>580</td><td align="right">-0.3058</td><td align="right">-0.3058</td></tr>
    <tr><td>300</td><td>11</td><td>cg24459563</td><td>RNF41</td><td>665</td><td align="right">-0.1834</td><td align="right">-0.1834</td></tr>
    <tr><td>301</td><td>11</td><td>cg18330203</td><td>RNF41</td><td>670</td><td align="right">-0.4792</td><td align="right">-0.4792</td></tr>
    <tr><td>336</td><td>12</td><td>cg22009923</td><td>PLOD3</td><td>705</td><td align="right">0.1708</td><td align="right">-0.1708</td></tr>
    <tr><td>337</td><td>12</td><td>cg13481359</td><td>PLOD3</td><td>746</td><td align="right">-0.4589</td><td align="right">-0.4589</td></tr>
    <tr><td>343</td><td>12</td><td>cg07675169'</td><td>PDXK</td><td>752</td><td align="right">0.4982</td><td align="right">-0.4982</td></tr>
    <tr><td>344</td><td>12</td><td>cg27196467</td><td>PDXK</td><td>706</td><td align="right">-0.3651</td><td align="right">-0.3651</td></tr>
    <tr><td>363</td><td>12</td><td>cg19789505</td><td>OSBP</td><td>725</td><td align="right">-0.1702</td><td align="right">-0.1702</td></tr>
    <tr><td>364</td><td>12</td><td>cg11251858</td><td>OSBP</td><td>706</td><td align="right">-0.3651</td><td align="right">-0.3651</td></tr>
    <tr><td>381</td><td>13</td><td>cg12237269</td><td>BLVRA</td><td>723</td><td align="right">0.3088</td><td align="right">-0.3088</td></tr>
    <tr><td>382</td><td>13</td><td>cg23290344</td><td>BLVRA</td><td>726</td><td align="right">-0.1835</td><td align="right">-0.1835</td></tr>
    <tr><td>389</td><td>13</td><td>cg26113512</td><td>TCN1</td><td>733</td><td align="right">-0.3945</td><td align="right">-0.3945</td></tr>
  </tbody>
</table>

## Supporting observations (`python checks.py`)

1. **Rows 1–20 repeat Table S5.** All 20 equal rows 1–20 of Supplementary Table S5 ("Pearson
   correlation coefficients (PCCs) of DNA methylation sites and genes in disease samples from 22
   paths") in site, gene, PCC and P-value. Table S5's last two rows (cg08377000 and cg03381111,
   both RAB25) are not in Table S7. Table S7 has 389 rows, the number of paths the text gives.
2. **The P-values imply one sample size in rows 1–20 only.** Solving
   the two-sided t test of a Pearson correlation for the sample size each row's PCC and P-value
   imply:
   - rows 1–20: 578 to 584 (median 584); 21 of Table S5's 22 rows give 584;
   - rows 21–80: 81 to 11,320 (median 1,105); 1 of 60 rows between 570 and 600;
   - rows 81–389: 73 to 16,012 (median 1,156); 4 of 309 rows between 570 and 600.
3. **P-value order.** With one sample size, a larger |PCC| has a smaller P-value. The Kendall
   rank correlation between |PCC| and −log10(P) is 0.99 for rows 1–20, 0.10 for rows 21–80 and
   −0.01 for rows 81–389. For example, row 351 (cg26021627, ZNF787) has PCC −0.4998 and P =
   7.35E-09, while row 357 (cg23022999, LOXL1) has PCC −0.1400 and P = 5.79E-37 and row 329
   (cg06388544, OTC) has PCC −0.1100 and P = 4.08E-38.
4. **Range and sign.** Rows 81–389: |PCC| 0.1002–0.4998, 248 negative and 61 positive. Rows
   21–80: |PCC| 0.1022–0.6267, with three values outside the generator's range (−0.6267, −0.5304,
   0.5564). Rows 1–20: −0.5558 to −0.3459, all negative.
5. **Stream positions.** The 309 rows use 291 distinct draws between 400 and 752. Draws 706–723
   are used twice (5 of the 18 pairs differ in printed sign). Draws 405–417, 515–518, 526–543,
   569–579, 666–669 and 734–745 (62 draws), and draws 0–399, are used by no row.
6. **Repeated P-values.** Ten P-values are printed twice, mostly seven rows apart: rows 86 and
   93, 87 and 94, 88 and 95, 89 and 96, 240 and 247, 241 and 248, 242 and 249, 243 and 250, 244
   and 251, and 263 and 290.
7. **P-value column.** Mantissas run from 1.00 to 9.99 and exponents from −4 to −50, spread
   evenly over that range (52, 77, 96, 77 and 87 values with exponents −4 to −9, −10 to −19,
   −20 to −29, −30 to −39 and −40 to −50).
8. **P-values and the MATLAB stream.** No run of six consecutive P-value exponents (rows 81–389)
   equals `randi([4 50])` anywhere in the first 200,000 draws of the seed-5489 stream, and no run
   of six mantissas equals `round(1 + 9*rand, 2)` or `randi([100 999])/100`.
9. **Printed precision.** 32 values with a final zero are printed with four decimals and 5 with
   three (listed in "Finding").
10. **Rows 1–80 and the recipe.** The longest run of consecutive rows equal to consecutive draws
    of the recipe, in the first 200,000 draws: 1 row for rows 1–20, 2 rows for rows 21–80 (rows
    70–71 at draw 182,315), 86 rows for rows 81–389 (rows 215–300 at draw 580).
11. **Signs.** For rows 215–300 (26 positive of 86), no window of 86 draws in the first
    1,000,000 draws of the seed-5489 stream has a threshold that separates the positive rows from
    the negative ones.
12. **The screen's replay kit.** All 96 values in `rngdetect_replay_kit/` (94 claimed) equal the
    published value of a row in `compare.csv` that uses the same draw.

## Not explained

- **Rows 1–80 of the PCC column.** Rows 1–20 are Table S5, whose P-values agree with its PCCs
  for about 584 samples. Rows 21–80 hold no run of more than two consecutive rows equal to consecutive draws of the
  `-randi([1000 5000])/10000` recipe in the first 200,000 draws of the stream (`checks.py`
  observation 10; a pair can occur by chance in that many draws, while rows 215–300 form one run
  of 86), and three of them lie outside its range.
  The `rngdetect` screen (version 0.6.1, CPU, ordered, sorted and trend matching; 34,246 streams
  of 1,105 seeds from NumPy, Python, R, Stata and MATLAB generators, the first 16,000 draws of
  each) finds no match in rows 21–80, signed or as |PCC|,
  while it finds the rows 81–121 put in the same file as a positive control
  (`screen/pcc_rows21_80_and_control/`).
- **The P-value column.** Its values do not follow from the printed PCCs (observations 2 and 3).
  No generator rule tried here reproduces them (observation 8), and the `rngdetect`
  screen finds no match for the mantissas or the exponents (`screen/pvalue_parts/`).
- **The signs.** Which 61 rows are printed as positive values. In no window of 86 draws among the first 1,000,000 of the stream does one threshold
  separate the positive rows 215–300 from the negative ones (`checks.py` observation 11).
- **Draws 0–399 and the 62 unused draws inside 400–752.** What they were used for is unknown;
  they may belong to other computations in the same MATLAB session.
- **The order of the runs.** Why the runs of draws are placed in the table out of stream order,
  and why one run (draws 706–723) is used twice.

## Open checks

- The number of disease samples in the TCGA ovarian cancer data set used for Table S5 and S7 is
  not stated in the paper; observation 2 implies about 584 for Table S5. Check against the TCGA
  data.
- Recompute a sample of the PCCs from TCGA ovarian cancer methylation and expression data for
  the listed site–gene pairs, for rows 1–80 and 81–389.
- The main text refers to the PCC table of the 22 paths as "Supplementary Table S3"; in the
  supplement that table is S5 and S3 is "Detail information of Figure 7".

## Technical notes

- **The screen's constants.** The automated screen fitted `-0.0999 - 0.4001*u`, printed as
  floor() to four decimals, to 94 of these values ("Generator details" below). That is the same
  number as `-(999 + ceil(4001*u))/10000`: `floor(-(999 + 4001*u))` equals `-(999 +
  ceil(4001*u))`. The screen's 7 blocks (draws 426–721) all lie inside the 13 runs above, and
  their 94 values plus the 2 it set aside (0.3551 and 0.229, printed as positive values) equal this
  repository's transcription at the same draws (`checks.py` observation 12).
- **`randi`.** `randi([1000 5000])` in MATLAB takes one `rand` draw per value; the program above
  writes it out as `999 + ceil(4001*rand)`, which does not depend on how `randi` is implemented.
- **Octave.** Octave's `rng('default')` is not MATLAB's start-up state, so `replay.m` loads that
  state from `mt19937_seed5489_state.txt` (the 624-word MT19937 state of seed 5489) when it runs
  in Octave.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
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
| F1B1 | 41598_2019_42010_MOESM1_ESM.pdf [page 12], | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(717)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(717, 1)` | 708–716 | 9 of 9 |
| F2B1 | 41598_2019_42010_MOESM1_ESM.pdf [page 13], | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(722)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(722, 1)` | 713–721 | 9 of 9 |
| F3B1 | 41598_2019_42010_MOESM1_ESM.pdf [page 6],  | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(445)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(445, 1)` | 426–444 | 18 of 18 |
| F4B1 | 41598_2019_42010_MOESM1_ESM.pdf [page 7],  | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(481)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(481, 1)` | 454–480 | 26 of 26 |
| F4B2 | 41598_2019_42010_MOESM1_ESM.pdf [page 7],  | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(454)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(454, 1)` | 445–453 | 9 of 9 |
| F5B1 | 41598_2019_42010_MOESM1_ESM.pdf [page 8],  | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(508)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(508, 1)` | 494–507 | 14 of 14 |
| F5B2 | 41598_2019_42010_MOESM1_ESM.pdf [page 8],  | `np.random.seed(5489)`, then `-0.0999 + -0.4001 * np.random.random_sample(490)` | `rng('default')`, then `-0.0999 + -0.4001 * rand(490, 1)` | 481–489 | 9 of 9 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `table_s7.csv` | Supplementary Table S7, all 389 rows, transcribed from the supplement PDF, with page numbers |
| `table_s5.csv` | Supplementary Table S5 (22 rows), transcribed from the supplement PDF |
| `transcribe_table_s7.py` | writes the two tables from `sources/41598_2019_42010_MOESM1_ESM.pdf` (PyMuPDF) |
| `replay.py` | regenerates the PCC column of rows 81–389 with NumPy and compares every row; exits non-zero on any mismatch |
| `replay.m`, `mt19937_seed5489_state.txt` | the same in MATLAB or GNU Octave (Octave loads MATLAB's start-up state from the text file) |
| `checks.py` | consistency checks: Table S5 vs S7, implied sample sizes, P-value order, stream positions, repeated values |
| `compare.csv` | written by `replay.py`: row, site, gene, draw, `u`, published, generated, diff, sign |
| `screen/` | the columns the original screen did not cover (rows 21–80 of PCC with a positive control; P-value mantissas and exponents) and the `rngdetect screen` output for them |
| `sources/` | the supplement PDF and the authors' GitHub files, for local reference; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This work is partly supported by National Natural Science Foundation of China (Grant Nos 61732012, 61520106006, 61861146002, 61672382, 61772370, 61702371, 61532008, U1611265, 61572447, and 61672203) and China Postdoctoral Science Foundation (Grant No. 2017M611619), and supported by the Scientific & Technological Base and Talent Special Program of the Guangxi Zhuang Autonomous Region, GuiKe AD18126015 and by “BAGUI Scholar” Program of Guangxi Province of China."
