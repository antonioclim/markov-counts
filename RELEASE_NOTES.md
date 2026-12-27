# Version 1.0.0

This edition brings together the finite coding, precision, arithmetic and interval-design experiments for three-state Markov chains. Each input is included. The full replay produces nine files, one of which lists SHA-256 digests of the other eight.

## Archived distribution

[Zenodo version 1.0.0](https://doi.org/10.5281/zenodo.25667868) contains the code, inputs and reference outputs in `markov-counts-1.0.0.zip`. The [citation guide](CITATION.md) gives the reference for this version.

## Reproducibility

- Exhaustive decoding covers all 2,187 paths at length five.
- The precision grid covers 19 steps, with eight integer counts at each step.
- The arithmetic checks include boundary cases and examples rejected by the full cube constraint.
- The interval-design checks verify 63 pair and 168 triple certificates. The output retains the case where excluding repeated tilts leaves no finite threshold under the stated budget.

The programs validate the supplied finite instances. Extending an input family requires a corresponding justification of the bounds and new independent checks. The results do not establish an asymptotic threshold for a finite sample.
