# Reproducing data in "Network characterization linc1393 in the maintenance of pluripotency provides the principles for lncRNA targets prediction" with a random number generator

**Summary**

- The 678 dots of Figure 6D (page 10), 339 in each of the two groups, sit at positions reproduced by R's `set.seed(11)` normal stream: `rnorm(339, 2.5, 0.7)` for "predicted binding sites with corresponding genes" and `abs(rnorm(339, 1.2, 0.5))` for "predicted binding sites with random genes". The two groups are consecutive stretches of one stream (positions 2759-3097 and 3098-3436, 0-based).
- The figure caption presents the dots as "interaction intensities between predicted binding sites of linc1281 and target genes obtained from Hi-C data"; the text says the Hi-C data are public (GEO: GSE96107). The paper does not say the values were simulated.
- All 678 dots lie within 0.003 pt of the generated position (largest difference 1.3e-4 axis units); the red mean +/- SD marks in the figure equal the mean +/- SD of the dots.
- Caveat: these values are positions in a vector figure, not printed numbers, so "reproduced" means within the drawing resolution of the PDF (0.005 pt is the pass limit).

## Paper

Weibo Hou, Ming Zong, Qi Zhao, Xu Yang, Jiaming Zhang, Shuanghui Liu, Xuanwen Li, Lijun Chen, Chun Tang, Xinyu Wang, Zhixiong Dong, Meiling Gao, Jianzhong Su, Qingran Kong.
"Network characterization linc1393 in the maintenance of pluripotency provides the principles for lncRNA targets prediction". *iScience* 26(8), 107469 (2023).
DOI: [10.1016/j.isci.2023.107469](https://doi.org/10.1016/j.isci.2023.107469). Europe PMC: [PMC10425947](https://europepmc.org/article/PMC/PMC10425947).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 6 validates the LncTargeter prediction tool on the lncRNA linc1281. Panel D is a dot plot (page 10 of the article PDF), y axis "Log10(interaction frequency)", with two groups of 339 dots, labelled on the figure's x axis "predicted binding sites with corresponding genes" and "predicted binding sites with random genes" (text in the graphic, not in the article XML), each with a red mean +/- SD mark. The paper's statements:

- Figure 6 caption: "(D) Dot plot showing interaction intensities between predicted binding sites of linc1281 and target genes obtained from Hi-C data."
- Results, "Validation and application of LncTargeter": "showed strong interactions between predicted binding sites and corresponding target genes". The Hi-C data are described as "public high-resolution Hi-C data for mESCs (GEO: GSE96107".
- Methods, "Hi-C data processing and analysis": "Hi-C data were downloaded from the GEO database". "Quantification and statistical analysis": "All statistical analyses were performed using R v4.1.0 software".
- Data and code availability: "The source code generated during this study is available via GitHub repository at https://github.com/summus-kong/LncTargeter." and "Any additional information required to reanalyze the data reported in this paper is available from the lead contact upon request."

There is no table or source-data file for Figure 6D, so the dots were read from the PDF's vector graphics (`extract_dots.py`, saved as `PMC10425947-fig6D-dots.csv`): each dot's vertical position in PDF points, converted to axis units with the six y-axis tick marks (0 to 5). Searching the article text and captions for `simulat`, `random`, `synthetic`, `seed`, `hypothetical`, `illustrat` and `example` finds no statement that these dots are simulated. The only "random" statement near them is "Random genes were included in the negative dataset." (Development of LncTargeter for prediction of lncRNA targets), which describes training data for the classifier, not plotted values.

## Finding

```r
set.seed(11)
invisible(rnorm(2759))                       # 2,759 draws that are not identified
corresponding <- rnorm(339, mean = 2.5, sd = 0.7)
random_genes  <- abs(rnorm(339, mean = 1.2, sd = 0.5))
```

- Dot *i* of each group is draw *i* of its block, in the order the dots are drawn in the PDF; the dots are not sorted by value (`checks.py`, item 4).
- Corresponding genes: mean 2.5, SD 0.7, stream positions 2759-3097. Random genes: mean 1.2, SD 0.5, positions 3098-3436, immediately after the first group. The means and SDs are round numbers, and with them no free parameter is fitted: all 678 dots fall within the drawing resolution.
- Two draws of the second group are negative (dots 47 and 294); the figure shows them at their absolute values (0.0034 and 0.0144), not at 0 or removed.
- The paper does not say these values were simulated.
- Run `python replay.py`; its last line is `678 of 678 dot positions reproduced (within 0.005 pt = 2.4e-04 axis units of the drawn position).` `Rscript replay.R` ends `678 of 678 dot positions reproduced in R (within 0.005 pt of the drawn position).`

## Published vs generated values

Axis units; "drawn" is the dot position read from the PDF, "generated" the draw (4 decimals; `compare.csv` has all 339 rows and full precision). Differences in the fourth decimal are the PDF's coordinate resolution.

<table>
<tr><th rowspan="2">dot</th><th colspan="2">predicted binding sites with corresponding genes<br>Log10(interaction frequency)</th><th colspan="2">predicted binding sites with random genes<br>Log10(interaction frequency)</th></tr>
<tr><th>drawn in Figure 6D</th><th>generated</th><th>drawn in Figure 6D</th><th>generated</th></tr>
<tr><td>1</td><td>2.0497</td><td>2.0497</td><td>0.8520</td><td>0.8519</td></tr>
<tr><td>2</td><td>2.5641</td><td>2.5641</td><td>1.3204</td><td>1.3204</td></tr>
<tr><td>3</td><td>1.4964</td><td>1.4965</td><td>1.1817</td><td>1.1817</td></tr>
<tr><td>4</td><td>1.8419</td><td>1.8420</td><td>1.1415</td><td>1.1415</td></tr>
<tr><td>5</td><td>2.5742</td><td>2.5742</td><td>0.7951</td><td>0.7951</td></tr>
<tr><td>47</td><td>2.6925</td><td>2.6926</td><td>0.0034</td><td>0.0035</td></tr>
<tr><td>294</td><td>2.7571</td><td>2.7571</td><td>0.0144</td><td>0.0144</td></tr>
<tr><td>335</td><td>2.5213</td><td>2.5214</td><td>1.3235</td><td>1.3235</td></tr>
<tr><td>336</td><td>1.7153</td><td>1.7153</td><td>1.4521</td><td>1.4521</td></tr>
<tr><td>337</td><td>3.0836</td><td>3.0836</td><td>1.7543</td><td>1.7544</td></tr>
<tr><td>338</td><td>3.6732</td><td>3.6732</td><td>1.1349</td><td>1.1349</td></tr>
<tr><td>339</td><td>1.2474</td><td>1.2475</td><td>1.8698</td><td>1.8697</td></tr>
</table>

## Figure overlays

Red ring: a published dot that the generator reproduces. Black `+` (white edge): the generated value, at the dot's own horizontal position and the generated value's vertical position; where the match holds it sits in the centre of its ring. Grey ring: an extracted dot that is not reproduced (none here). The close-ups show the middle of each group (`python make_overlays.py`).

![Figure 6D: 678 of 678 points reproduced](overlays/figure_6_overlay.png)

Figure 6D of Hou et al. 2023 (CC BY-NC-ND 4.0), with markers added.

![Figure 6D, corresponding genes, close-up: 339 of 339 points reproduced](overlays/figure_6_zoom_corresponding_genes.png)

Figure 6D of Hou et al. 2023 (CC BY-NC-ND 4.0), with markers added.

![Figure 6D, random genes, close-up: 339 of 339 points reproduced](overlays/figure_6_zoom_random_genes.png)

Figure 6D of Hou et al. 2023 (CC BY-NC-ND 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. The six y-axis ticks fit a straight line to within 0.0013 pt, so one conversion (358.2295 - 20.6364 x value, in pt) serves the whole axis.
2. The dots are close to normally distributed: skewness 0.100 and excess kurtosis -0.104 (corresponding genes), 0.115 and -0.190 (random genes). Sample means are 2.6047 and 1.2243, SDs 0.7183 and 0.4791.
3. The red mean +/- SD marks equal the sample mean +/- SD of the dots (1.8864 and 3.3230; 0.7452 and 1.7035 against 0.7452 and 1.7034), so the figure's summary was computed from these same dots.
4. 52.1% and 47.9% of consecutive dots rise: the dots are in draw order, not sorted.
5. Largest |drawn - generated| is 1.09e-4 axis units (0.0022 pt) and 1.34e-4 (0.0028 pt); the PDF stores coordinates to 0.001 pt.
6. Dots 47 and 294 of the random-genes group (0.003413 and 0.014365) are the absolute values of negative draws (generated 0.003499 and 0.014373).

## Not explained

- The 2,759 draws before position 2759 (0-based) are not identified. They would come from earlier `rnorm` calls in the same R session, but the screen found no other match in this article.
- Why the second group is reflected at 0 (`abs`); a clip or filter does not reproduce dots 47 and 294.
- Horizontal positions of the dots (a swarm layout of the vertical values) were not examined; they carry no further stream information found here.
- The screen's own findings listed 335 of the right-group dots and missed the left group and the reflected dots; this repository extends them to all 678.

## Open checks

- Compare the dots with the actual Hi-C interaction frequencies of the 339 predicted binding-site/target-gene pairs and 339 random-gene pairs, which would need the GEO data (GSE96107) and the authors' pair lists; they are not part of the paper or its supplement.
- Figure S5D (Hi-C, DLD-1 cells) in Document S1 (`mmc1.pdf`, fetched from the PMC Open Access bucket) could not be tested: the screen's marker finder detects no vector dot families in that file.
- Whether the plotting script of the authors (LncTargeter repository) contains this `rnorm` call was not checked.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access article PDF figure screen, 2026-11-17).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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

## Technical notes

R's default `rnorm` uses inversion with two 32-bit uniforms per normal, so a stream position counts normals (position *p* is the (*p*+1)-th draw after `set.seed(11)`). `replay.py` implements R's seeding, Mersenne Twister, `unif_rand` and Wichura's AS241 `qnorm` in NumPy and agrees with R. The "0 of 291" and "0 of 44" in the table under "Generator details" below come from the screen's replay kit, which holds float32 page coordinates to a tolerance of 5e-8 as if they were printed values (it also covers only the second group, with a fitted scale); this repository's `replay.py` and `replay.R` compare in axis units with a 0.005 pt limit and cover both groups.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10425947.1/PMC10425947.1.pdf [page 10], y 'p10-fam0' | — (R's generator) | R: `set.seed(11)`, then `333.4664429750986 + -10.318389878425785 * rnorm(3391)` | 3098–3390 | 0 of 291 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC10425947.1/PMC10425947.1.pdf [page 10], y 'p10-fam0' | — (R's generator) | R: `set.seed(11)`, then `333.46633707296274 + -10.31858341408324 * rnorm(3437)` | 3392–3436 | 0 of 44 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC10425947-fig6D-dots.csv` | the 678 dots of Figure 6D: PDF position (pt) and axis value |
| `figure_6D_elements.json` | y-axis tick positions and the red cap lines read from the PDF |
| `extract_dots.py` | reads the dots from `sources/article.pdf` (needs PyMuPDF) |
| `replay.py` | NumPy regeneration of all dots; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks (no generator needed) |
| `compare.csv` | drawn, generated and difference for every dot |
| `make_overlays.py`, `overlays/` | draws the markers on Figure 6D of `sources/article.pdf` (needs PyMuPDF and matplotlib); reads `PMC10425947-fig6D-dot-positions.csv` (each dot's x and y position on page 10, written by `extract_dot_x.py`) |
| `requirements.txt`, `.gitignore` | `numpy`; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgments). "This work was supported by the 10.13039/501100017577 Basic Public Welfare Research Program of Zhejiang Province (LY22C120001)."
