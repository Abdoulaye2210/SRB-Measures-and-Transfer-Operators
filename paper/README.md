# Part IV: the paper

Abdoulaye Thiam, **Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms**, preprint, January 2027.

**[PDF, 120 pages](Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf)**

| | |
|:---|:---|
| **Comments** | 120 pages, 13 figures, 4 tables. Part IV of a six-part series. This version of January 2027 is newer than the versions on arXiv |
| **Key words and phrases** | SRB measures, transfer operators, stability of hyperbolic sets, Gibbs measures, volume lemma, spectral gap |
| **Subjects** | Dynamical Systems (math.DS); Mathematical Physics (math-ph); Probability (math.PR) |
| **MSC classes** | 37D20, 37A25, 37C20, 37C40, 37D35 |
| **Cite as** | [arXiv:2604.18929](https://arxiv.org/abs/2604.18929) [math.DS] |
| **DOI** | [10.48550/arXiv.2604.18929](https://doi.org/10.48550/arXiv.2604.18929) |
| **ResearchGate** | [researchgate.net/publication/404203456](https://www.researchgate.net/publication/404203456) |
| **License** | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

Back to the [main page of the repository](../README.md), with the abstract and with colour figures of the same examples.

## Figures of the paper

<p align="center"><img src="figures/figure_01.png" width="720" alt="Figure 1 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_02.png" width="720" alt="Figure 2 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_03.png" width="720" alt="Figure 3 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_03_srb_orbits.csv">figure_03_srb_orbits.csv</a></sub></p>

<p align="center"><img src="figures/figure_04.png" width="720" alt="Figure 4 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_04_perturbed_partition.csv">figure_04_perturbed_partition.csv</a></sub></p>

<p align="center"><img src="figures/figure_05.png" width="720" alt="Figure 5 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_06.png" width="720" alt="Figure 6 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_07.png" width="720" alt="Figure 7 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_07_cat_points.csv">figure_07_cat_points.csv</a></sub></p>

<p align="center"><img src="figures/figure_08.png" width="720" alt="Figure 8 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_09.png" width="720" alt="Figure 9 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_10.png" width="720" alt="Figure 10 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_11.png" width="720" alt="Figure 11 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_11_worst_case.csv">figure_11_worst_case.csv</a></sub></p>

<p align="center"><img src="figures/figure_12.png" width="720" alt="Figure 12 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_12_cantor_average.csv">figure_12_cantor_average.csv</a></sub></p>

<p align="center"><img src="figures/figure_13.png" width="720" alt="Figure 13 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_13_conjugacy_exponent.csv">figure_13_conjugacy_exponent.csv</a></sub></p>

## Tables of the paper

<p align="center"><img src="figures/table_1.png" width="720" alt="Table 1 of the paper with its caption"></p>

<p align="center"><img src="figures/table_2.png" width="720" alt="Table 2 of the paper with its caption"></p>

<p align="center"><img src="figures/table_3.png" width="720" alt="Table 3 of the paper with its caption"></p>

<p align="center"><img src="figures/table_4.png" width="720" alt="Table 4 of the paper with its caption"></p>

## Programs

The programs are in the folder [`programs`](programs), and what they print is in the folder [`data`](data).

| Program | What it computes | Recorded run |
|---|---|---|
| `p4_verify.py`, `p4_catmap.py` | Section 6, Figures 5, 6 and 8 to 10 (88 comparisons) | 88 of 88 checks pass, 54 of 54 printed values found in the source; ran to its end |
| `p4_sharp.py` | Section 8, Tables 3 and 4 | ran to its end |
| `p4_graphs.py` | the points of Figures 3, 4, 7 and 11 to 13 | ran to its end |
| `p4_figures.py` | the picture files of the figures, with `figtools.py`, `threads.c`, `fields.c` and `surface_render.c` | all picture files equal to those of the paper |

`checks.py` and `graphs.py` are helper files.

A printed decimal is compared at the precision printed: a value that ends in an ellipsis must be a truncation of the computed value, any other value must be its rounding.

### How to run

```
cd programs
pip install -r requirements.txt
python p4_sharp.py                         # one program, prints its results
python p4_graphs.py --write curves         # the points of the curves of the figures
FIGURES_OUT=pictures python p4_figures.py  # the picture files of the figures (needs GCC)
```

`p4_verify.py`, and `p4_graphs.py` without `--write`, compare their results with the numbers in the LaTeX source of the paper. They look for the file `Part_IV.tex` in the folder that is named in the environment variable `SERIES_TEX_DIR`.

### Which function draws which figure

| Figure | Function | Picture files |
|---|---|---|
| 1 | `gibbs_equiv` | `horseshoe_measure.pdf`, `bowen_quotients.pdf`, `solenoid.png` |
| 4 | `perturbed_partition` | `leaves_linear.pdf`, `leaves_perturbed.pdf` |
| 8 | `normalized_balls` | `normalized_balls.png` |
| 12 | `cantor_shift` | `cantor_shift.pdf` |
| 13 | `conjugacy_exponent` | `psi_torus.png`, `bar_signed_v.png` |

## Data

**Coordinates of the curves.** Each file has the columns `curve`, `x` and `y`, or the two end points `x1`, `y1`, `x2`, `y2` of segments and the two corners of rectangles, with the numbers of the LaTeX drawing of the figure. They are the values on its axes, up to a change of unit in some figures.

| File | Figure | Curves | Points |
|---|---|---|---:|
| [`figure_03_srb_orbits.csv`](data/figure_03_srb_orbits.csv) | 3 | 2 | 6000 |
| [`figure_04_perturbed_partition.csv`](data/figure_04_perturbed_partition.csv) | 4 | 27 | 181 |
| [`figure_07_cat_points.csv`](data/figure_07_cat_points.csv) | 7 | 4 | 175 |
| [`figure_11_worst_case.csv`](data/figure_11_worst_case.csv) | 11 | 3 | 111 |
| [`figure_12_cantor_average.csv`](data/figure_12_cantor_average.csv) | 12 | 2 | 482 |
| [`figure_13_conjugacy_exponent.csv`](data/figure_13_conjugacy_exponent.csv) | 13 | 3 | 914 |

**What the programs print.** [`p4_catmap.txt`](data/p4_catmap.txt), [`p4_graphs.txt`](data/p4_graphs.txt), [`p4_results.md`](data/p4_results.md), [`p4_sharp.txt`](data/p4_sharp.txt), [`p4_verify.txt`](data/p4_verify.txt). The file `p4_results.md` has all comparisons one by one.

© 2027 Abdoulaye Thiam. The paper, the figures, the tables, the programs and the data are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). Everybody may use, change and share them, on the condition that the author is named.
