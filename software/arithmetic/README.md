# Finite arithmetic checks

This component examines the pair score in Proposition 4.8 and the finite example in Section VI. It requires only the Python standard library. The two examples share nominal masses proportional to $(1,\sqrt 2,\sqrt 3)$. Each is a finite calculation. Neither computes the unrestricted supremum or a minimax code.

Run the suite from the software directory. To inspect just this component from that directory, use

```sh
python3 -IB -c "import sys, json; sys.path.insert(0, '.'); from arithmetic.run import run, negative_tests; print(json.dumps(run(), indent=2)); print(negative_tests())"
```

Adding `-O` before `-c` preserves every scientific check. No command in this component writes files. The numerical functions read neither the manuscript nor the reference outputs. The driver validates the input, computes results, then compares them with the complete records in `expected/`. Use an integer-preserving JSON reader for the large signed indices. Spreadsheet number formats and binary floating-point conversions can lose digits.

## Angular score

The input contains seven strictly increasing integer radii, starting at 1 and ending at 65,536. The first six cannot exceed 32. The reference schedule is in `inputs/cube.json`. The filtered grid routine accepts integer radii from 1 to 65,536. The separate direct reference routine is limited to 32. Changing the schedule requires new reference counts.

Let $a=\sqrt2$, $b=\sqrt3$, $Z=1+a+b$ and $f(v)=6v_1+3av_2+2bv_3$. The reciprocal mass functional is $Zf(v)/6$. The cube uses the maximum coordinate norm. The score uses the larger **Euclidean** length of the two vectors. A score exceeding one quarter requires both vectors to satisfy $\|v\|_\infty^2|f(v)|<12$. Indeed, for unit directions the product of the absolute determinant and the absolute inner product is at most one half, and $Z>4$.

Each dyadic shell uses a unimodular basis with verified determinant. Cramer's rule gives an enclosing integer coefficient box. In a shell from $m$ to $n$, approximating the radicals from below at scale $S=10^{22}$ introduces an error of at most $5nm^3$ in the last transformed coordinate. The box includes this error. The algorithm reconstructs all candidate vectors, checks all three coordinates against the shell and compares the exact algebraic form with the strict bound. Only the sign with first nonzero coordinate positive is retained.

The score comparison works in the integer basis $1,a,b,ab$. It uses the orthogonal projection followed by the contrast transformation. Ranking compares sixth powers by cross multiplication. Decimal bounds are half-open integer intervals divided by $10^{18}$. The large cube has 170 representatives after filtering, giving 14,365 pairs. Of these, 96 exceed one quarter. This guarantees that both leading scores lie above the filter threshold. The inventory digest hashes the sorted signed decimal triples with commas and a single LF after each triple.

For the unit cube, 12 representatives pass the filter. All 13 sign representatives enter a separate direct ranking of 78 pairs. The controls include five vectors with first coordinate in range and another coordinate outside the unit cube. These probes guard against checking just one coordinate.

## Finite threshold example

The two positive, balanced 3 by 3 tables sum individually to the given length. Each of the two return vectors has three positive entries totalling at most the length. The remaining fields in `inputs/witness.json` specify the two tilt numerators, their common positive denominator, the two field widths followed by the side width, the negative power of two defining the bit threshold, the outer radius and cap for the bands, and two increasing precisions for square-root enclosures.

This fixture uses the tilt $(5,7)/64$. The bit is one at equality. Bands are assigned to the greatest allowed index satisfying the radius inequality. The field index is $\lfloor 2^b x+1/2\rfloor$, including for negative inputs. Both endpoints of each outward rational enclosure must give the same index. For these data the two field indices agree across tables until a single fractional bit is added to the second field.

The reference record uses the following conventions.

- Each row in `fields` contains the first field, second field and refined second field, in that order.
- The eight entries of `margins_1e14` give lower bounds in units of $10^{-14}$ of a cell. The two side margins precede the three field margins for each table. Each reported integer is rounded down.
- The four entries in `positive_slices` and `residual_slacks` run through table–return combinations with the return index varying faster. Within each combination, slice $j$, row $i$, column $k$ stores the triple count $A_{ijk}$. All 108 counts are positive. Each slack is the minimum over residual row margins, column margins and total minus each matched row–column sum.
- The completion reserves a unit in every off-diagonal position, then uses integral augmenting paths. A separate audit checks both sets of margins and the return totals. These counts suffice for the Euler circuit existence argument. No trajectory of billions of symbols is expanded.

## Failure controls

The driver rejects duplicate keys, nonintegral numbers, booleans in integer fields, unknown or missing fields, inconsistent dimensions and unsupported parameter domains. The negative suite additionally checks invalid inventories, ambiguous rounding, thresholds and bands, infeasible flows and mutated reference data. All controls use explicit exceptions. The driver is intended only for the documented fixtures. Validating a schema does not establish a general theorem about arbitrary replacement data.
