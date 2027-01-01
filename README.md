# Finite checks for minimax coding of Markov transition counts with lag-two side information

**Antonio Clim · Version 2.0.0**

How much can the order of visits help an encoder when the receiver already has a count of returns after two steps? This distribution gives finite examples, exact arithmetic and reproducible checks for that question. A second comparison asks how the answer changes when both parties can use the same random choice of a coding rule.

## Start with two paths

Use Python 3.10 or later with its standard library. The programs require no installation of packages, external data, network connection or random seed. Extract the entire archive into an empty directory, preserving the hidden file `.gitattributes`. Open a terminal in the directory containing this file.

```sh
python3 -IBS examples/lag_two.py
python3 -IBS examples/lag_two.py 1121 2111
```

The first command gives the same sorted edges for both paths, yet the weighted labels are 282 and 543. The second illustrates two four-letter words that distinguish the two shared rules. To try other paths, supply one or more strings of at least three digits from 1, 2 and 3.

## Reproduce the results

```sh
python3 -IBS verify.py
python3 -IBS verify.py --replay
```

On Windows with the Python launcher, use the following commands in PowerShell.

```powershell
py -3 -IBS examples/lag_two.py
py -3 -IBS verify.py
py -3 -IBS verify.py --replay
```

A successful run finishes with `PASS` and exit code zero. The quick check verifies the inventory and the 26 digests in `SHA256SUMS.txt`, inspects the recorded assignments against the source and checks selected identities. It does not rerun the six calculations. The manifest excludes itself. Use a trusted external archive digest to establish the integrity of the whole copy.

With `--replay`, the verifier also runs all six programs, the example and the independent support calculation in both normal and optimised modes. It checks each regenerated JSON file against its stored bytes. Only CRLF in captured standard output is converted to LF. Keep stored files in their original LF form. Each of the 32 lines beginning with `Rejected` reports an expected failure of a deliberately altered program.

The verifier expects exactly 27 files and the documented directories. It ignores a root Git administration entry. Redirect logs and experimental results outside the directory. Use a separate working copy for changes and keep the original as a reference.

## Explore the calculations

| Question | Where to start |
| --- | --- |
| What does the receiver observe? | [Model, inputs and algorithms](docs/experiments.md) |
| What do the numerical bounds mean? | [Reading the results](docs/results.md) |
| How can I repeat a single calculation? | Run e.g. `python3 -IBS src/certificate.py` and compare standard output with [the reference](results/certificate.json). |
| How are attainable observations checked independently? | Run `python3 -IBS tests/independent_check.py`. |
| How do I reproduce the earlier uniform example? | [Release history](RELEASE_NOTES.md) |

The calculations check finite statements and coefficients used in analytical arguments. Uniform conclusions over a continuum of kernels or over unbounded lengths require the proofs. No separate manuscript files are needed to run the software.

## Citation and reuse

See [CITATION.md](CITATION.md) for the two versions and [CITATION.cff](CITATION.cff) for machine-readable metadata. The code is under MIT. The original documentation, reference data and results are under CC BY 4.0 where protected. See [RIGHTS.md](RIGHTS.md) for attribution and scope.
