# Markups and the Uniqueness of Equilibrium in Production Networks

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25306343 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25306344

## What this is

A paper (`paper/markups_uniqueness_networks.pdf`, with its LaTeX source), the programs behind its numerical
and exact checks (`code/`), and their saved outputs (`results/`).

## Summary

In a production network with CES technologies and no distortions the competitive equilibrium is efficient.
Markups break this link: input prices follow cost shares, while factor incomes follow the money that remains
after every markup along a supply chain. The paper asks when the equilibrium is unique. Goods are ordered in
blocks of common elasticity theta_1, ..., theta_L from final demand (block 1, with the household) upstream;
a producer buys only from its own block or from blocks further upstream; cycles inside a block, branching
and depth are unrestricted. Let Gamma be the sum of |theta_{l+1} - theta_l|.

- **Uniqueness.** If Gamma < theta_L, every network in the class has exactly one equilibrium for every
  vector of factor supplies, for any markups and any number of factors, and relative factor demand falls
  with relative wages at a rate of at least theta_L - Gamma. If Gamma = theta_L there is at most one
  equilibrium (exactly one for acyclic networks with two factors).
- **Sharpness.** If Gamma > theta_L, some acyclic network with these elasticities and with every gross
  markup below any given bound above one has three equilibria at equal factor supplies; the multiplicity
  comes from cumulative markups along long chains. For two blocks the condition is theta_D <= 2 theta_U.
- **Bounded dispersion of cumulative markups.** If the products of reciprocal markups along complete supply
  paths differ by at most the factor chi, every two-block network with two factors has a unique equilibrium
  when theta_U > kappa(chi)(theta_D - theta_U), with kappa(chi) = ((sqrt(chi)-1)/(sqrt(chi)+1))^2 (at
  equality, when the network is acyclic), and some such network has three equilibria when the inequality is
  reversed. If all complete supply paths carry the same cumulative markup (chi = 1), the equilibrium with two
  factors is unique for any elasticities. Equal markups at every producer are not enough: when supply chains
  differ in length, they can produce multiplicity.
- **Example.** A two-block network with theta_D = 7/2 and Cobb-Douglas upstream goods has relative capital
  demand (1+4r^2)/(r(4+r^2)) and three equilibria at equal supplies; with the same prices and no markups the
  demand is (9+r^2)/(r(1+9r^2)) and the equilibrium is unique.

Limits. The results concern static equilibrium with fixed markups, productivities and input links. The
uniqueness results require the ordered block structure; the usual nested specification in which every
industry buys from every other through an inner nest with a different elasticity is not ordered and is not
covered. Existence at the boundary Gamma = theta_L is proved only for acyclic networks with two factors; the
bound on dispersion and the result for equal cumulative markups are proved for two factors, and the
bound is sharp for two blocks. The sharpness results show that
some network in the class has several equilibria; the constructions are examples with long chains of
marked producers and a large share of markup income. Nothing is measured, and nothing is said about
stability under an adjustment process. The closest earlier work: Baqaee and Farhi (2019, 2020) on nonlinear
propagation and on markups and misallocation in production networks, whose distinction between cost-based
and revenue-based input-output matrices underlies the identity used here; Bigio and La'O (2020) and Liu
(2019) on wedges in networks, mostly with Cobb-Douglas technologies (where Gamma = 0 and the equilibrium is
unique); Dhyne, Kikkawa, Kong, Mogstad and Tintelnot (2023) on uniqueness and multiplicity when links are
formed with fixed costs; and general uniqueness conditions of Arrow and Hahn (1971), Mas-Colell (1991),
Allen, Arkolakis and Li (2024) and Kucheryavyy, Lyn and Rodriguez-Clare (2023). The paper has a section on
its limits, and its last section lists which statements are proved, which are checked numerically and which
are only computed.

## How to run

Python 3.11.0 with mpmath and sympy (`requirements.txt`). From any folder:

    python3 -I code/check_ordered.py
    python3 -I code/check_leakage.py
    python3 -I code/examples.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) The first checks the slope
identity and the uniqueness bound on random ordered networks and writes `results/check_ordered.out`; the
second checks the interface bound and the bound under bounded dispersion of markups and writes
`results/check_leakage.out`; the third builds the networks of the sharpness results and the example and
writes `results/examples.out`. Together they take about six minutes. `code/README.md` gives the run time of
each program and the statements it supports. To rebuild the paper: `pdflatex markups_uniqueness_networks.tex`,
three times, in `paper/`; the figure is drawn in the source with pgfplots, and the reference list is written
out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the
problem, directed the work at each stage, decided which results to pursue and set the standards of
verification. Under that direction the AI systems were used to derive and check the proofs, to write the
programs, to run the computations and to draft the text. The author has read the statements of the results and
followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line
verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and
corrected them where needed. The author is responsible for the content and for any errors. The results have not
yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Markups and the Uniqueness of Equilibrium in Production Networks.* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25306343 (all versions); https://github.com/tatashbar/markups-uniqueness-production-networks.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
