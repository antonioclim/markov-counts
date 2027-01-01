# Reading the results

## Path and table encoders

At T = 2 there are 81 four-letter words. The construction requires correct recovery on the 24 words whose first three letters avoid state 3. These give seven tables. A table key such as `1112` represents the sorted edges 11 and 12. A four-letter entry under `lost_words` instead denotes a word in chronological order.

In [certificate.json](../results/certificate.json), `assignments` gives the message for each required input. The keys for `table_fixed`, `I`, `II` and `constant_or_w3` are tables. The last rule indexes the seven tables in lexicographic order. The keys for `path` are the eight prefixes of length three. Only table `1221` needs its two prefixes distinguished. All unlisted inputs send message 1. Unused decoding cells count as failures.

The field `alphabet` reports the number of distinct messages used. For each rule of size K the messages must be integers covering exactly 1 through K. By contrast, `fixed.assignments` counts the 4⁵ attempted assignments in a five-table obstruction.

| Observation at risk 1/10 | Minimum with path access | Minimum with table access |
| --- | ---: | ---: |
| E1, E2 or E3 | 4 | 5 |
| E0 or w₃ alone | 7 | 7 |

These conclusions use the analytical bounds for the stationary class as well as the finite calculations. The joint interval in [comparison.json](../results/comparison.json) includes 219977/2256000 and excludes 4398229/32805000. A four-message table code attains the latter risk at independence. Its uniform attainment over the full class is not asserted.

At independence the common denominator is 90⁴ = 65,610,000. For the weighted record the three-message list bound has success numerator 48,466,102. The four-message list bound gives 59,403,942 before accounting for conflicts across labels. The smallest relevant fourth-to-fifth gap is 2,590,400. Subtracting it leaves 56,813,542 for a four-message table encoder. With w₃ alone the six-message list bound gives 53,647,560.

## Shared randomness

At risk 59/400 the weighted record requires five messages for a deterministic table code and four with shared randomness over the stationary class. The sender and receiver share a choice between rules I and II with probabilities 47/87 and 40/87. In either rule the ambiguous required cell has label 141 and message 3. The decoder returns table `1221`. Rule I misses `1121` among the required words and rule II misses `2111`.

Read an omission key such as `141/1112` as a weighted label followed by a table. The three matrices under `matrices` in [independent.json](../results/independent.json) have denominator 5,640. Their keys are 0, A and B. The loss numerators use the common denominator 90 × 5,640³ = 16,146,552,960,000.

| Calculation | Result | Interpretation |
| --- | ---: | --- |
| Minimise the worst loss over fixed omissions | 2,387,667,432,310 | Numerator for the deterministic lower bound |
| Allow a different omission at each kernel | 1,997,240,747,013 | Weaker numerator, insufficient for separation |
| Bound the mixture risk | 28913999/196272000 | Upper bound below 59/400 |
| Bound the deterministic risk from below | 108088159/730944000 | Lower bound above 59/400 |

The order of the two decisions matters. The bounds separate the rules at the stated risk. The calculations do not establish that both thresholds are optimal.

## Records and structural checks

[records.json](../results/records.json) stores attainable image sizes in the order E1, E2, E3. At T = 39 the sizes are all 10,108. At 40 they are 10,836, 10,837 and 10,837. At 47 they are 17,501, 17,571 and 17,572. The ambient simplex at 47 has 19,600 integer triples. Some cannot arise from a path.

[encoding.json](../results/encoding.json) records 19,607 ordered families of non-empty subsets of three labels on one to five vertices. The field `dictionary.graphs` counts families with multiplicity. The field `dictionary.distinct_labeled_graphs` counts 647 labelled graphs distinguished by vertex count and edge set. Vertex permutations are retained. The precision tests use all triples in each ambient simplex.

[structure.json](../results/structure.json) covers 962 boundary contexts. The synthetic two-dimensional translations test a single measurement at a time. Reversing the sign of a shift fails in 40,989 comparisons. These tests are algebraic checks, independent of any two-state model. The zero-set checks in `records.json` concern quadratic forms on a finite grid. No volume is estimated.

## Deliberate errors and scope

The full verifier introduces each change in memory and requires a specific error in a fresh optimised interpreter. Cases 1–20 change counts, bounds, weights, quantifiers or structural identities. Cases 21 and 22 give each shared rule an extra symbol in turn. Cases 23–31 test ranges, types, lengths, the path rule, the default symbol and the seven-message index. Case 32 drops the vertex count from the graph key.

The checks establish reproducibility for these finite inputs. The arguments for all kernels in the class, uniform estimates at increasing lengths and decreasing tolerances, translated volumes and packing orders require mathematical proofs.
