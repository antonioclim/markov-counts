# Model, inputs and algorithms

## What the encoder and decoder see

Take a stationary path of T + 2 states. The target is the table of directed transitions in the first T edges. The last state contributes to the observation at the decoder but adds no edge to the target. For each state i, let wᵢ count the positions where the current state and the state two steps later both equal i. A table encoder sees only the target. A path encoder can also use the order of the visits. An error occurs if the decoder fails to recover the entire table.

The main three-state comparison uses p = (40, 47, 3)/90. The class consists of transition matrices with stationary distribution p and every entry at least 1/40. At independence every row equals p. The weighted label is h = 141w₁ + 120w₂ + 1880w₃.

| Record | Observation |
| --- | --- |
| E0 | One constant label |
| E1 | h |
| E2 | (h, w₃) |
| E3 | (w₁, w₂, w₃) |

The observation w₃ alone provides a further comparison. It is different from E2. At T = 2, the ten attainable vectors have different weighted labels. Thus E1, E2 and E3 distinguish exactly the same classes at this length.

## Example with five transitions

Read each string by sliding a window of width three. Keep the first edge of each window and compare its first and last states. Sort the edges with multiplicity to represent the table.

| Path | Sorted edges | Vector | h |
| --- | --- | --- | ---: |
| 1121121 | 11, 11, 12, 12, 21 | (2, 0, 0) | 282 |
| 1112121 | 11, 11, 12, 12, 21 | (3, 1, 0) | 543 |

The [earlier calculation](../CITATION.md) used the same two paths with a uniform stationary distribution and unweighted totals 2 and 4. The example above concerns the observation. The message counts below are calculated at a different length.

## Reproduce each experiment

Run `python3 -IBS src/certificate.py` from the root, replacing the file name as needed. Each program prints JSON. The reference file has the same stem under `results/`. Inputs are constants or are generated exhaustively in the source. Integers are exact. Read strings such as `59/400` as rational numbers. The section labels refer to *Minimax coding of Markov transition counts with lag-two side information*. Letters identify appendices.

| Program | Sections | Calculation |
| --- | --- | --- |
| [comparison](../src/comparison.py) | I, V, C | Evaluate the two paths, group 81 four-letter words per kernel, rank table masses, find conflicts and test an endpoint colouring at independence. |
| [certificate](../src/certificate.py) | V, C | Exercise encoders, enumerate 1,024 assignments on five tables and evaluate ten possible omissions at three stationary kernels. Check the two losses under shared randomness. |
| [independent](../src/independent.py) | I, V, C | Construct matrices from their rows, split by prefix and conditional mass, recover the 30 omission numerators and check finite list tails. |
| [records](../src/records.py) | IV, V, B, C | Propagate the possible vectors for each final pair up to T = 47. Check separate grids, integer lifts, the quadratic coordinate map and zeros in a finite box. |
| [structure](../src/structure.py) | III, A | Construct integer contrasts for every choice of four boundary symbols on alphabets of size 3, 4 and 5. Test translations and half-open grids in two dimensions. |
| [encoding](../src/encoding.py) | II, III, VI, VII | Evaluate likelihood ratios, compare greedy colouring algorithms, recover tables using endpoint constraints and test thresholds and perturbed weights. |

## Independent check of support

The recurrence in `records.py` stores a bit for each possible triple in base 48. Since no count exceeds 47, incrementing a count produces no carry. To extend this range, change the radix and rederive the bounds and reference values.

[The independent check](../tests/independent_check.py) instead splits the path into odd and even positions. Each lag-two coincidence is a repeat inside one of these subsequences. Combining their possible repeat vectors yields the support. The test compares this construction with direct enumeration for T from 1 to 7, then checks the image sizes of the three records at each of the 47 lengths against the reference data. It requires positive support for all words.

See [Reading the results](results.md) for the numerical comparisons and their limitations.
