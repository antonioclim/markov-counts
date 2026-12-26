# Finite checks for the three-state examples

Run the verification command from the software root. The importable functions
`examples.run.run()` and `examples.run.negative_tests()` perform no writes.
They use only the Python standard library. The results are deterministic.
Fractions in the output use reduced strings, including integer-valued results.

## Design and evidence

- `inputs/design.json` contains the word pair, the two transition laws, the lengths and list sizes, the separate grid experiment, the binning domain, the scale cut-offs and the risk comparison. Each fraction is a pair of positive coprime integers giving numerator and denominator. Parameters are fixed for this reproduction.
- `expected/anchors.json` contains independently tabulated checks. The module compares all 35 rows of list probabilities and all 20 finite rank-two sums against these values. It also checks the five-transition witness, incidence counts, grid labels and support comparison.
- `design.py` validates the structured inputs. `experiments.py` computes probabilities. `slabs.py` counts integer differences and forms the sums. `run.py` compares the results and exercises invalid inputs in memory. An invalid input or a mismatch raises an exception in both standard and optimised execution.

## What the outputs mean

### A path, its table and its side information

A word of length T+2 gives T transitions in the row-major table and T opportunities for a two-step return. The likelihood uses all T+1 transitions. Counts are indexed by states 1, 2 and 3. The two words given in Section I have the same table and the same final two symbols. Changing the final symbol from 1 to 2 in the first word must invalidate this example. The incidence check counts distinct pairs of tables and return vectors, without weighting them by frequency.

For the two laws in Section I, the stationary masses are uniform. The exact scalar observation is equivalent to the total number of returns at each fixed T. Both kernels are constructed from the input contrasts. They are scaled by a common denominator for integer enumeration. The program checks positivity, stationarity, the two-step identity for the underlying matrices and normalisation of each path law.

For each label the code takes the M largest **joint** masses of table and label. A mixture averages the two complete path laws before sorting. Mixing the transition matrices would give a different law. The column `known` gives the optimum under either separately known kernel. The other columns use the equal mixture and the mixture with weights 3/4 and 1/4 on the positive and negative perturbations. At T=1 the check includes all nine list sizes, the closed formula for each joint mass and 101 mixture weights per size.

A finite saddle certificate goes beyond the grid comparison. Swapping the first two states interchanges the path laws and preserves each label. A fair shared coin selects either a maximising list for the equal mixture or its reflected list. Exact payoff checks show that both laws attain the same mixture optimum under this rule. The equal mixture gives the matching upper bound on the smaller payoff. This certifies the path experiment restricted to these two laws. It does not optimise over all admissible kernels.

The shifted-grid experiment uses different stationary masses. At T=1 the two return events are returns to states 1 and 2, respectively. The two entries in `origins_scaled` are origins multiplied by the square root of two. The step is in the original H units. Squared integer comparisons implement the floor rule without rounding the radical.

### Binning and ranks

For each of 30 pairs of bin and list sizes, the code enumerates every assignment. It compares the probability of choosing the first item uniformly among tied items with both the average occupied fraction and the geometric-series formula.

For exact observation, Table I gives three choices of unnormalised masses. The integer kernels are given by x+y+z=0 at rank one, x+y=0 and z=0 at rank two, and the zero vector at rank three. Their counts in a cube of integer radius R are 3R(R+1)+1, 2R+1 and 1. Direct enumeration checks each formula for R=1,…,13. The weighted sums are evaluated at T=J⁴, L=J² and u=1, with J ranging over nine powers of two. Each sum is checked against its expansion in the first and second harmonic sums.

For the rank-two example with positive step, the normalised reciprocal masses are (2+√2, 2+√2, 1+√2). The bound on the absolute weighted difference is Th=1/d, where d is `denominator_of_delta` and d=1 corresponds to h=1/T. The column m equals J. For z fixed, x+y must be a nearest integer to −z/√2. The program tests the two adjacent integers and uses the exact multiplicity of each accepted sum. Forty counts are cross-checked against three-dimensional enumeration. The resulting finite values of F are the weighted sums in Theorem 2. Inferences about minimum message counts or exponents require separate arguments.

### Risk and scope

The support calculation substitutes the stated beta and error tolerance in the conditional exponent formulas of Sections I and IV. It checks the strict one-position weight obstruction below ten and the pair test at equality. The savings multiply log-base-two of T to leading order. These figures do not give finite block lengths for attaining those savings. The code checks the arithmetic implications of the theorems. It does not establish their asymptotic proofs.
