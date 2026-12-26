# Finite checks of interval designs

Run the verification command from the software root. The module uses only
the Python standard library. The functions in `run.py` read fixed local
inputs. They neither invoke an optimiser nor write certificates.

## Scope of the experiment

At length three, enumerate all 243 words of five states drawn from
{0, 1, 2}. Record the first three transitions in a row-major table and
count two-step returns to each state at the three starting times. The
result consists of 146 distinct table–return pairs and 65 distinct tables.
The 243 words are common to both experiments. Frequencies over these words
count configurations. They are not probabilities for the unknown chain.

The stationary masses are proportional to 1, √2 and √3. The label is the
floor of the origin-shifted return statistic divided by the step in
`inputs/instance.json`. Contrast coordinates are formed on the count scale.
For the half-trace λ and label y, prefer a table when |λ − 2j| ≤ 2, where
j is the floor of √2 times three times the cell midpoint divided by 22,
reduced modulo three. The third rotated coordinate sets the bit at value
three, including equality. Outward-rounded bounds have denominator 10³⁶.
Indeterminate comparisons stop verification. The first two scores give
strict rank orders on the 65 tables at each of the six tilts.

## Exact optimisation certificates

The input format is specified in `inputs/description.txt`. For each ratio
1, 2 or 4, test every unordered tuple with repetition. The 21 pairs and
56 triples per ratio yield 63 and 168 certificates. Column zero stores the
price t. The two budgets per position are one plus the total mass in the
corresponding 64 gaps, bounded by rt and t respectively. Rivals must have
different tables, equal labels and equal bits. Identical return vectors or
two preferred tables impose a unit separation at that position. For other
rivals impose unit total mass over independent choices of one rival per
position of a given base. A position without such a rival already suffices.

The pair programme uses individual gap masses and auxiliary variables.
The triple programme uses cumulative masses and explicit unions of rival
intervals. Both minimise x₀ subject to Ax ≤ b and x ≥ 0. For the supplied
primal x and dual y, verify all primal constraints, y ≥ 0,
e₀ + Aᵀy ≥ 0 and x₀ = −bᵀy. Clearing denominators on each side gives
integer comparisons. This certifies the price of each finite relaxation.
Greedy cuts and their subsequent pruning do not certify a minimum integral
alphabet.

## Interpreting the two thresholds

`finite_rule` assigns a finite price even to a repeated tilt. For subsets
of size s in a list of length s + 1, choose the least observed threshold
with strictly fewer than 1/(s + 1) of ordered draws above it. The code
checks the conditional expectation identity at each slot. `finite_design`
uses this selection. Merge the rounded cuts across subsets, keep at least
one cut per axis and remove redundant cuts in order. At each step the
decoder must separate identical returns and preserve every preferred table.
Each base can be ambiguous in at most s − 1 positions. Word histograms
are indexed by the number of ambiguous or incorrectly decoded positions,
starting at zero. Charges count both bit values and all field pairs.

`repeat_exclusion_only` gives a sensitivity check on the threshold. Assign
infinite cost to repeated physical tilts. Distinct perturbations with equal
rank orders and bits remain separate tilts. Ten such perturbations extend
the six-tilt pool to sixteen. The extensions shift the first numerator by
1/2³⁶ or 2/2³⁶, omitting the third base tilt. Rank and bit equality are
checked on every table. The output gives the threshold and selection under
this changed rule. A null threshold means that no finite threshold meets
the strict tail test. There is no second rounding experiment for this rule.

In particular, 96 of the 216 ordered triples from six tilts repeat a tilt.
The strict test for four positions then fails even when every feasible
triple is affordable. With sixteen tilts the count is 736 of 4,096 and
the thresholds are finite. The extra constraint on preferred pairs and
the absence of a superimposed diameter grid distinguish these checks from
the general construction of Theorem 4.7. Neither experiment certifies its
asymptotic complexity, optimal list length or a uniform minimax risk.

## Additional finite witnesses

The three rows of `inputs/boundary.json` contain a record number, a dyadic
exponent b, consecutive integers m and m + 1, a length T and two integral
vectors. Check 2⁴ᵇ ≤ T³ < 2⁴⁽ᵇ⁺¹⁾, primitivity, non-collinearity and the
following conditions for both vectors v at m. At least one vector must fail
at m + 1. Put L(v) = (1 + √2 + √3)(v₁ + v₂/√2 + v₃/√3).

- m⁴ ‖v‖₂⁴ ≤ T³ 10⁶⁰
- m² T³ L(v)² ≤ 10³⁰

The second comparison uses signs in the real biquadratic field. The
witnesses test only the supplied vectors. They provide no exhaustion of
the lattice or bound on an infinite supremum.

## Reproducibility

`compute()` calculates the result independently of `expected/report.json`.
`run()` compares the complete typed result with that file. The reference
records finite design outputs and additional threshold diagnostics.
`negative_tests()` mutates data in memory to test both syntactic and
mathematical rejection, including duplicate indices, invalid rational
coefficients, infeasible dual vectors and a strict duality gap.
