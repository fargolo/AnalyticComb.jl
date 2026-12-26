# AnalyticComb.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://fargolo.github.io/AnalyticComb.jl/dev/)
[![Build Status](https://github.com/fargolo/AnalyticComb.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/fargolo/AnalyticComb.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/fargolo/AnalyticComb.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/fargolo/AnalyticComb.jl)


# Introduction  

In 1751, Euler was studying the number of ways in which a given convex polygon could be decomposed into triangles by diagonal lines.[^1]  

He realized that the progression of numbers in the solution $S = 1, 2, 5, 14, 42, 132,...$ was directly related to the coefficients of the series expansion of the polynomial fraction $\frac{1 − 2a − \sqrt{1−4a}}{2aa}$, that is:
$1 + 2a + 5a^2 + 14a^3 + 42a^4 + 132a^5 + ...$

Given any constructable combinatorial structure, one can use a set of operators to find a generating function and then approach the problem analytically.

See the [docs](https://fargolo.github.io/AnalyticComb.jl/dev/).

Check the text book by [Flajolet & Sedgewick](https://algo.inria.fr/flajolet/Publications/book.pdf) and [Coursera's full course by Robert Sedgewick](https://www.coursera.org/learn/analytic-combinatorics) for more.  

Kudos to [Ricardo Bittencourt](https://github.com/ricbit/) for his introductory texts on the subject and for helping in an initial implementation.  

# Quick start  

## Install  

Python package sympy is required for some utilities.  

```
$python -m pip install --upgrade pip
$pip install sympy
```

Then, from Julia:  
```
pkg>add AnalyticComb
```

## Example

This software can be used to solve problems such as Polya's problem of partitions with restricted summands [^2]. What is the number of ways of giving change of 99 cents using pennies (1 cent), nickels (5 cents), dimes (10 cents) and quarters (25 cents)?

```
julia> using AnalyticComb
julia> restricted_sum_part_gf([1,5,10,25]) # examine the generating function from specification SEQ(z)*SEQ(z^5)*SEQ(z^10)*SEQ(z^25)
                 1                  
────────────────────────────────────
        ⎛     5⎞ ⎛     10⎞ ⎛     25⎞
(1 - z)⋅⎝1 - z ⎠⋅⎝1 - z  ⎠⋅⎝1 - z  ⎠

julia>restricted_sum_part(99,[1,5,10,25]) # Counts for 99 as a sum of elements in (1,5,10,25).
213
```

## Marked Bivariate Generating Functions & Exact Moments

Using an auxiliary variable $u$ to mark combinatorial parameters (Chapter III of Flajolet & Sedgewick), `bgf_moments` and `weighted_bin_runs_moments` compute exact analytical expectations, variances, and standard deviations via symbolic/automatic differentiation at $u = 1$:

```julia
julia> using AnalyticComb

julia> z, u = SymPy.symbols("z u");

julia> bgf_moments(SEQ(z / (1 - z), u), 10; z=z, u=u) # Summands in compositions of n=10
(mean = 5.5, var = 2.25, std = 1.5, count = 512.0)

julia> weighted_bin_runs_moments(0.4, 0.6, 3, 50; mode="length_ge") # Total points in runs >= 3
(mean = 6.72, var = 20.677632, std = 4.547266431604816, count = 1.0)
```

![BGF Exact Moments for Binary Runs](docs/src/assets/bgf_moments_runs.png)

## Markov Runs, Patterns, Transfer Graphs & Singularity Analysis

`AnalyticComb.jl` also provides analytical tools for autocorrelated processes, pattern matching, graph dynamics, and pole extraction (Chapters III–V):

- **Markov Binary Runs:** `estimate_markov_params`, `markov_bin_runs_bgf`, `markov_bin_runs_moments`, `markov_bin_runs_pval`
- **Motif & Pattern Occurrences:** `autocorrelation_poly`, `pattern_occurrences_bgf`, `pattern_occurrences_moments`, `pattern_waiting_prob`, `pattern_pval`
- **Transfer Matrices, Graphs & Random Mappings:** `transfer_matrix_moments`, `transfer_matrix_gf`, `graph_walks_count`, `graph_closed_walks_gf`, `random_mapping_moments`
- **Dominant Singularity / Pole Extraction:** `dominant_pole`, `runs_dominant_pole`, `markov_dominant_pole`
- **Saddle-Point Large Deviations & Run Automata (Ch. VIII.9, IX.5–IX.10):** `transfer_matrix_cgf`, `transfer_matrix_saddlepoint_pval`, `saddlepoint_pval_from_cgf`, `markov_bin_runs_automaton`, `markov_bin_runs_saddlepoint_pval`, `weighted_bin_runs_saddlepoint_pval`, `pattern_markov_automaton`, `pattern_saddlepoint_pval`
- **Cyclostationary (Periodic-Markov) Transfer Matrices (Ch. V.6):** `estimate_periodic_markov_params`, `periodic_transfer_matrix_cgf`, `periodic_transfer_matrix_moments`, `periodic_transfer_matrix_saddlepoint_pval`, `periodic_markov_bin_runs_moments`, `periodic_markov_bin_runs_saddlepoint_pval`

See the [Markov, Patterns & Graphs Vignette](docs/src/vignette_markov_graphs.md) for worked data-analysis examples.

[^1]: Flajolet, P., & Sedgewick, R. (2009). Analytic combinatorics. Cambridge University press. Page 20
[^2]: Ibid. page 43
