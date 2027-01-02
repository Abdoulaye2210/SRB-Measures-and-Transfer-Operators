# SRB measures and transfer operators

The paper with its programs, data, tables and figures

> Abdoulaye Thiam, **Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms**, preprint, January 2027. Part IV of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.
>
> **[Open the paper (PDF, 120 pages)](paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf)**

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

Author: Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA, athiam@allenuniversity.edu

<p align="center"><img src="figures/srb_measures.png" width="900" alt="Densities of 100 million points of forward and of backward orbits on the torus"></p>

**Figure 1.** The SRB measures of $`f_{\delta}`$ with $`\delta = 0.9`$ (a) and of its inverse (b): the density of $`10^{8}`$ points of 40 000 orbits on a grid of $`240 \times 240`$ cells (values above 3 have the darkest colour). The points of forward orbits accumulate along unstable manifolds, those of backward orbits along stable manifolds. Both measures are singular.

## Abstract of the paper

This Part carries the thermodynamic formalism of subshifts of finite type of Part I over to basic sets of diffeomorphisms, by means of the Markov coding of Part III. The main theorems of the classical theory are proved with closed formulas for their constants: the stability of hyperbolic sets, the spectral gap of the transfer operator of a Hölder potential, the equivalence of three characterizations of its Gibbs measure, the volume lemmas of Bowen and Ruelle for diffeomorphisms of class $`C^{1+\beta}`$, the characterization of attractors, and the entropy formula for Sinai-Ruelle-Bowen measures. These constants are uniform, but far from sharp. The new results concern optimal exponents and better constants. If a Hölder potential $`\varphi`$ is known up to an error $`\varepsilon`$ in the uniform norm, the largest possible error of the average of a Hölder function $`G`$ with respect to its equilibrium state is given by an exact formula. It is asymptotic to $`2\sigma_{\varphi}(G)\varepsilon^{1/2}`$, where $`\sigma_{\varphi}^{2}(G)`$ is the asymptotic variance. If the diffeomorphism is perturbed, and the perturbation has the size $`\varepsilon`$ in the $`C^{1}`$ distance, the averages of functions with Hölder exponent $`\alpha`$ change by at most a constant times $`\varepsilon^{\alpha}(\log(1/\varepsilon))^{1/2}`$, and the exponent $`\alpha`$ is the best possible. For attractors this compares the time averages of a system with those of an approximate model. We compute the derivative of the pressure along a family of diffeomorphisms. We prove the Gibbs property on Bowen balls with constants which depend on the regularity of the potential and on the gaps in the specification property, but not on a Markov partition, and we bound the rate of equidistribution of weighted periodic orbits. This is Part IV of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.

## What is computed here

The paper carries the thermodynamic formalism over to Axiom A diffeomorphisms. The Sinai-Ruelle-Bowen (SRB) measure describes the time averages of almost every orbit near an attractor; the paper proves its characterizations, the volume lemmas and the entropy formula with explicit constants, and it finds the best exponents in the stability of averages. The programs compute the examples:

- the SRB measures of the maps $`f_{\delta}(x_{1}, x_{2}) = (2x_{1} + x_{2} + \delta\,\sin(2\pi x_{1})/(2\pi), x_{1} + x_{2})`$ of the torus and of their inverses, their Lyapunov exponents and their entropy (Pesin formula);
- the conjugacy between the automorphism with the matrix $`\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)`$ and an area-preserving perturbation, found along orbits;
- exact volumes of Bowen balls, numbers of periodic points, and the rate at which volume escapes from a horseshoe;
- the largest change of an average when the potential is changed by at most $`\varepsilon`$: the exact function and its law $`2\sigma\varepsilon^{1/2}`$;
- two examples which show that the exponents of the stability theorems are the best possible: the translation of a Cantor set, and a conjugacy of Weierstrass type.

## Figures

*Figure 1 stands at the top of this page.*

<p align="center"><img src="figures/lyapunov_exponents.png" width="900" alt="Entropy, sum of the Lyapunov exponents, and an average as functions of the parameter"></p>

**Figure 2.** The SRB measure of $`f_{\delta}`$ as a function of $`\delta`$, from simulations of 20 000 orbits with 3000 steps for each $`\delta`$. (a) By the Pesin formula its entropy is the positive exponent $`\chi_{1}`$; it is smaller than the topological entropy 0.9624, which does not depend on $`\delta`$. (b) The sum of the exponents is negative for $`\delta > 0`$: the volume is contracted. (c) The average of $`\cos(2\pi x_{1})`$, with two standard errors.

<p align="center"><img src="figures/conjugacy.png" width="900" alt="Stable and unstable lines of a torus automorphism and their images for a perturbed map"></p>

**Figure 3.** Structural stability. (a) Pieces of the stable and of the unstable line of the fixed point of the automorphism, and the square $`R_{1}`$ of its Markov partition. (b) Their images under the conjugacy $`h`$ with the area-preserving map $`g_{\delta}`$, $`\delta = 0.6`$, which are the stable and the unstable manifold of its fixed point.

<p align="center"><img src="figures/bowen_balls.png" width="900" alt="Bowen balls of a torus automorphism and their exact volumes"></p>

**Figure 4.** The Volume Lemma in an exact example. (a) The Bowen balls $`B_{n}(x, \varepsilon)`$ for $`n = 1, 2, 3`$ in the coordinates of the unstable and the stable direction. (b) The same sets after rescaling of the unstable coordinate. (c) The volume, divided by $`\varphi^{2}\varepsilon^{2}\,\exp(S_{n}\varphi^{u})`$, lies between $`4/(1 + \varphi^{-4(n-1)})`$ and 4.

<p align="center"><img src="figures/periodic_points.png" width="900" alt="Periodic points of a torus automorphism of periods 4 and 5 and the errors of their numbers"></p>

**Figure 5.** Periodic points of the automorphism. (a), (b) The 45 points with $`f^{4}(x) = x`$ and the 121 points with $`f^{5}(x) = x`$, with one orbit each. (c) The relative errors of the numbers of periodic points: $`e^{-2nh}`$ for the coding shift, but only $`2e^{-nh}`$ for the torus, because the fixed point has three codes.

<p align="center"><img src="figures/affine_horseshoe.png" width="900" alt="Strips of points that stay in a square for one, two and three steps"></p>

**Figure 6.** Escape of volume from a horseshoe (Example 7.7). The points whose first $`n`$ iterates stay in the square form $`2^{n}`$ strips of the total area $`(36/25)(2/3)^{n}`$; the factor 2/3 is $`\exp\,P(\varphi^{u})`$.

<p align="center"><img src="figures/sharp_stability.png" width="900" alt="Largest change of an average as a function of the size of the perturbation"></p>

**Figure 7.** Sharp stability (Main Theorem 8.1). The largest change of the average of $`G`$ when the potential is changed by at most $`\varepsilon`$ in the uniform norm, in three examples. It follows the law $`2\sigma\varepsilon^{1/2}`$ until it reaches the largest possible value, at $`\varepsilon = 0.063, 0.178`$ and 0.241.

<p align="center"><img src="figures/cantor_translation.png" width="900" alt="Construction of the Cantor set and the log-periodic change of an average under translation"></p>

**Figure 8.** The exponent $`\alpha`$ is the best possible (Example 8.5). (a) The middle-third Cantor set $`C`$ and the distances of the points of $`C + 1/18`$ from $`C`$. (b) When the system is translated by $`t`$, the average of $`\operatorname{dist}(\cdot , C)^{\alpha}`$ changes by $`t^{\alpha}`$ times a function of $`\log\,t`$ with the period $`\log\,3`$.

<p align="center"><img src="figures/weierstrass_conjugacy.png" width="900" alt="A conjugacy that is only Hölder continuous, on the torus and along the unstable line"></p>

**Figure 9.** The exponent of the conjugacy is the best possible (Proposition 8.9). (a) The function $`\psi(y) = -\sum a^{-k-1}\,\cos(2\pi(B^{k} y)_{1})`$ on the torus, $`a = \varphi`$, $`B=\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)`$. (b) Its values along the unstable line of 0. (c) The difference $`\psi(te') - \psi(0)`$ lies between two multiples of $`t^{1/2}`$.

## Tables

The program `check_tables.py` compares 28 statements of the paper (numbers and bounds) with the values computed here; all agree (`data/printed_and_computed.csv`).

Constants of the automorphism $`f_{C}`$ with the matrix $`\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)`$, $`\varphi = (1 + \sqrt{5})/2`$ (from Table 2 of the paper):

| Quantity | Value |
|---|---|
| hyperbolicity constant | $`\varphi^{-2} = 0.3819\dots`$ |
| Lipschitz constant | $`\varphi^{2} = 2.6180\dots`$ |
| expansiveness constant | $`1/(20\sqrt{2} \varphi^{2}) = 0.01350\dots`$ |
| stability threshold | $`1/(480\sqrt{2} \varphi^{2}) = 5.62\ldots\cdot 10^{-4}`$ |
| Hölder exponent of the conjugacy | $`\log\,2/(2\,\log\,\varphi) = 0.7202\dots`$ |
| topological entropy | $`2\,\log\,\varphi = 0.9624\dots`$ |
| second eigenvalue on functions of one symbol | $`\varphi^{-4} = 0.1458\dots`$ |
| volume of Bowen balls, $`\varepsilon^{-2} \operatorname{vol}(B_{n}) e^{-S_{n}\varphi^{u}}`$ | between 8.22 and 10.48 |
| points of period $`n`$ | $`\varphi^{2n} + \varphi^{-2n} - 2`$ |

The law of the largest change of an average, $`2\sigma\varepsilon^{1/2}`$ (from Table 4 and Section 8.1):

| Example | $`2\sigma`$ | largest possible change | reached at $`\varepsilon`$ |
|---|---:|---:|---:|
| golden mean shift, $`\varphi = 0`$ | 0.60 | 0.276 | 0.241 |
| Bernoulli potential, $`p = 0.7`$ | 0.92 | 0.3 | 0.178 |
| potential of Ising type, $`\beta = 1`$ | 5.44 | 1 | 0.063 |

Lyapunov exponents of the SRB measure of $`f_{\delta}`$ (simulation, standard errors below 0.0003; `data/lyapunov_exponents.csv`):

| $`\delta`$ | $`\chi_{1}`$ = entropy | $`\chi_{1} + \chi_{2}`$ |
|---:|---:|---:|
| 0.0 | 0.9624 | 0.0000 |
| 0.2 | 0.9616 | -0.0102 |
| 0.4 | 0.9594 | -0.0425 |
| 0.6 | 0.9557 | -0.1045 |
| 0.8 | 0.9506 | -0.2194 |
| 0.9 | 0.9477 | -0.3242 |

## Contents

| File | Contents |
|:---|:---|
| **[The paper (PDF)](paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf)** | Version of January 2027, 120 pages |
| [`paper/figures/`](paper/figures/) | The 13 figures and the 4 tables of the paper as pictures |
| [`paper/programs/`](paper/programs/) | The programs that are named in the paper |
| [`paper/data/`](paper/data/) | What these programs print, and the coordinates of the curves in the figures of the paper |
| **Programs** |  |
| [`srb_measures.py`](srb_measures.py) | All computations: orbits and densities, Lyapunov exponents, conjugacy, Bowen balls, periodic points, largest change of averages, Cantor set, function $`\psi`$ |
| [`make_data.py`](make_data.py) | Writes the tables of `data/` |
| [`figures.py`](figures.py) | Draws the figures of `figures/` |
| [`plotstyle.py`](plotstyle.py) | Colours and letters of the figures |
| [`check_tables.py`](check_tables.py) | Compares the numbers and bounds of the paper with the computed values |
| **Data**, in the folder [`data/`](data/) |  |
| [`srb_density_forward.csv`](data/srb_density_forward.csv) | Density of forward orbits, $`\delta = 0.9`$, on 240 rows ($`x_1`$) and 240 columns ($`x_2`$) |
| [`srb_density_backward.csv`](data/srb_density_backward.csv) | The same for backward orbits |
| [`lyapunov_exponents.csv`](data/lyapunov_exponents.csv) | Exponents and the average of $`\cos(2\pi x_{1})`$ with standard errors, 20 values of $`\delta`$ |
| [`bowen_balls.csv`](data/bowen_balls.csv) | Exact volumes of the Bowen balls and their bounds |
| [`periodic_points.csv`](data/periodic_points.csv) | The points of period 4 and of period 5 |
| [`periodic_point_counts.csv`](data/periodic_point_counts.csv) | Numbers of periodic points and relative errors |
| [`affine_horseshoe_area.csv`](data/affine_horseshoe_area.csv) | Areas of the strips of the affine horseshoe |
| [`largest_change.csv`](data/largest_change.csv) | Largest change of an average and its law, three examples |
| [`cantor_translation.csv`](data/cantor_translation.csv) | Change of the average under translation of the Cantor set |
| [`psi_on_the_unstable_line.csv`](data/psi_on_the_unstable_line.csv) | The function $`\psi`$ along the unstable line |
| [`psi_near_zero.csv`](data/psi_near_zero.csv) | $`\psi(te') - \psi(0)`$ for small $`t`$ |
| [`printed_and_computed.csv`](data/printed_and_computed.csv) | The printed numbers beside the computed ones |

## How to repeat the computations

```
pip install -r requirements.txt
python srb_measures.py        # prints the main numbers
python make_data.py           # writes data/ (about two minutes; the simulations use fixed seeds)
python figures.py             # draws figures/
python check_tables.py        # compares with the paper
```

## The six Parts

| Part | Title | Paper | Programs and data |
|---|---|---|---|
| I | Equivalent Characterizations, Limit Theorems, and Sharp Stability Estimates for Gibbs Measures on Subshifts of Finite Type with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants/blob/main/paper/Thiam_2027_Part_I_Gibbs_Measures_on_Subshifts_of_Finite_Type.pdf) | [Gibbs-Measures-Explicit-Constants](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants) |
| II | The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems | [PDF](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions/blob/main/paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf) | [Topological-Pressure-and-Phase-Transitions](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions) |
| III | From Uniform Hyperbolicity to Symbolic Dynamics through Shadowing, Markov Partitions, and the Coding of Axiom A Diffeomorphisms with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions/blob/main/paper/Thiam_2027_Part_III_Shadowing_Markov_Partitions_and_Coding_of_Axiom_A_Diffeomorphisms.pdf) | [Shadowing-and-Markov-Partitions](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions) |
| IV | Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms | [PDF](paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf) | this repository |
| V | Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities | [PDF](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms/blob/main/paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf) | [Limit-Theorems-for-Axiom-A-Diffeomorphisms](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms) |
| VI | Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems/blob/main/paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf) | [Multifractal-Analysis-and-Fluctuation-Theorems](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems) |

## Citation

```bibtex
@misc{Thiam2026PartIV,
  author = {Abdoulaye Thiam},
  title  = {Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume
            Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms},
  year   = {2026},
  note   = {Part IV of a six-part series on the thermodynamic formalism of hyperbolic
            dynamical systems. Preprint, version of January 2027},
  doi    = {10.48550/arXiv.2604.18929},
  eprint = {2604.18929},
  archivePrefix = {arXiv}
}
```

© 2026 Abdoulaye Thiam. The paper, the programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.
