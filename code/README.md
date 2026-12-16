# Programs for "Markups and the Uniqueness of Equilibrium in Production Networks"

Python 3.11.0 with mpmath (1.3) and sympy (1.14). Each program runs from any folder in isolated mode
(`python3 -I code/<name>.py`, or the full path to the program) and writes its printed output to `results/`.
Assertions must be enabled (do not use `python -O`): the programs stop if a checked statement fails. No data are
read; random networks are drawn with a fixed seed, so every run gives the same output. Run times are wall times
of one run on a desktop computer.

Theorems, propositions, lemmas and sections are those of the paper.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `network.py` | - | - | module imported by the others: marked CES networks, prices (by monotone iteration or in supplier-first order for acyclic networks), cost shares, factor payments per final dollar, relative demand R(r) and its log slope, ordinary exposures |
| `check_ordered.py` | 3 min | `results/check_ordered.out` | random ordered networks (2 to 4 blocks, cycles inside blocks, markups in [1,3]): the identity of Proposition 1 against finite-difference slopes, the range of the interface contrasts, the bound theta_L - Gamma of Theorem 1(a) with two factors, and the secant bound of Theorem 1(a) with three factors |
| `check_leakage.py` | 1.5 min | `results/check_leakage.out` | Lemma 5 on 200,000 random distributions with 2 to 5 atoms; the bound of Theorem 3(a) on random acyclic ordered networks, with chi computed from all supply paths |
| `examples.py` | 1 to 1.5 min | `results/examples.out` | the mirror networks of Theorem 3(c) (unit slope equals the formula; three equilibria for one case); the spine networks of Theorem 2 for two elasticity sequences with markups at most 6/5 (unit slope below the bound of the proof; three equilibria); Proposition 2 with a third factor; the example of Section 6 in exact arithmetic (sympy) and against the network computation; the thresholds quoted in Sections 5 and 6 |

## Notes

- Slopes are central differences in log r at 30 to 40 significant digits; equilibria are located by sign
  changes of log R on a grid of log r in [-40, 40] and refined by a root finder. These are numerical checks
  on examples; the proofs are in the paper.
- The formulas of Section 6 are checked exactly with sympy (factorizations, roots, derivative numerators).
