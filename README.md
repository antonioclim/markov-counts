# Finite checks for minimax coding of Markov transition counts with quantised side information

**Antonio Clim** · Bucharest University of Economic Studies · Version 1.0.0

[![Version 1.0.0, DOI 10.5281/zenodo.25667868](https://zenodo.org/badge/DOI/10.5281/zenodo.25667868.svg)](https://doi.org/10.5281/zenodo.25667868)

A sender keeps the transition counts of a Markov path. The receiver knows a statistic of two-step returns. Two paths can have the same transition table and different return counts. How can the sender encode the table without observing the receiver’s label?

The programs reproduce finite examples for *Minimax coding of Markov transition counts with quantised side information*. They include a complete decoder for a small instance, exact arithmetic checks and independently verifiable certificates for two families of interval designs.

To reproduce these calculations, use the [Zenodo archive for version 1.0.0](https://doi.org/10.5281/zenodo.25667868) and cite the [software version](CITATION.md). The [concept DOI](https://doi.org/10.5281/zenodo.25667867) covers all versions.

## Start with two paths

Use Python 3.10 or later. Run the following commands at the root of an unmodified copy. On Windows, replace `python3` with `py -3` if you use the Python launcher.

```sh
python3 -IBS check.py
python3 -IBS examples/paths.py
python3 -IBS check.py --replay
```

The example sends message **18** on both paths. The receiver uses label 2 on one path and 4 on the other and reconstructs the same nine counts each time. The full replay rejects 138 negative test cases and compares nine output files byte for byte against [the reference results](results/SHA256SUMS.txt). It needs a writable temporary directory and leaves the distribution unchanged.

## Inspect the evidence

| Question | Experiment | Evidence to inspect |
| --- | --- | --- |
| How many messages suffice at length five? | [Coding](software/coding/README.md) | [Decoder](results/decoder.csv) for 825 used label–message pairs. All 2,187 paths decode without error. The largest fibre forces 249 symbols and the construction attains this bound. |
| How does a grid affect the count? | [Precision](software/precision/README.md) | [Nineteen rows](results/factor.csv) at length 4,096. The finite factor is distinct from an optimal alphabet size. |
| Which arithmetic comparisons are exact? | [Arithmetic](software/arithmetic/README.md) | [Witnesses](results/arithmetic.json) include cube boundaries, tie cases and a change of one fractional bit. |
| What changes when repeated tilts are excluded? | [Certificates](software/certificates/README.md) | [Costs and thresholds](results/certificates.json) on 243 words. With six choices, 96 of the 216 ordered triples have infinite cost under exclusion, exceeding a quarter of the total. |
| Which examples depend on the law or the label? | [Examples](software/examples/README.md) | [Small cases](results/examples.json) and the [negative checks](results/negative_tests.json) expose the conventions used. |

Run `python3 -IBS examples/thresholds.py` to read the triple-design results. Each row gives the pool size, ratio, fraction of infinite costs, original threshold and threshold with repeated physical tilts excluded. The latter threshold is finite for the pool of 16.

## Reproduce or extend

For the shorter run, use `python3 -IBS software/verify.py` and expect 108 negative checks. To retain fresh outputs, use a new sibling directory.

```sh
python3 -IBS software/verify.py --certificates --output ../verified-results
```

The [software guide](software/README.md) describes the inputs, tests and expected records. The [reproduction protocol](REPRODUCING.md) explains how to distinguish a changed input from an implementation error. No third-party package, network connection or optimisation solver is required.

The 63 pair and 168 triple certificates establish the costs of specified linear relaxations. The finite cut construction permits repeated tilts. The exclusion test recomputes thresholds and selections only. The preferred-table constraint and the absence of the full diameter grid also distinguish these experiments from the general construction in Theorem 4.7. The finite calculations do not prove the asymptotic results.

[Citation](CITATION.md) · [Machine-readable metadata](CITATION.cff) · [Rights](RIGHTS.md) · [Release notes](RELEASE_NOTES.md)
