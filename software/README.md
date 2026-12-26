# Minimax coding of Markov transition counts with quantised side information

Finite reproductions for the paper by Antonio Clim. These checks cover named instances and arithmetic steps. None computes the general minimax law from samples. The scientific code needs only Python 3.10 or later and its standard library. The tested interpreter was Python 3.12.16 on Linux. No package installation, network access, random seed or solver is required.

## Run

Extract the complete folder into a fresh directory. Open a terminal there. The first command checks the examples, the finite code, the cubic grid and the arithmetic cases. The second includes the independent certificate checks. Both commands keep the input tree unchanged. The third saves results to a **new sibling directory**.

```sh
python3 -IB verify.py
python3 -IB -O verify.py --certificates
python3 -IB verify.py --certificates --output ../verified-results
```

On Windows with the Python launcher, the corresponding prefix is `py -3 -IB`. The Windows commands have not been tested. Python's isolated mode and disabled bytecode output keep replay independent of user packages and local caches. Use an unmodified extracted copy. The strict manifest rejects additional files, changes, missing entries, links and name collisions. An existing output destination is refused. A digest list detects accidental changes and does not authenticate the publisher.

On success the core run reports 108 rejected cases. The full run reports 138. A failed check exits with nonzero status. The output contains JSON results for each selected module, a list of negative checks, a complete decoder table, the exact slab factors and a digest manifest. Read rational strings as fractions. For CSV files set columns to text on import to avoid date conversion or rounding.

## What to inspect

| Directory | Input and computation | Independent check or limit |
|---|---|---|
| coding | Two example words and an exhaustive length-five, zero-error code for uniform masses | Reconstruct the table from edge strings for every word. The largest fibre is a lower bound. |
| examples | Two laws, finite lists, side cells, ranks and the position budget | Includes a separate direct enumeration of the table and return statistics. Arithmetic consequences of theorems do not prove those theorems. |
| precision | The normalised cubic example and 19 steps, with eight radii per step | Compares small boxes with a direct cubic-norm test. The factor at fixed length is distinct from an alphabet size. |
| arithmetic | Nominal-mass cube and the finite rounding example | Includes an unfiltered enumeration at radius one, two interval precisions, tie cases and four integral flow completions. |
| certificates | Fixed data for two finite linear programme families and three extra witnesses | Optional verification of 63 and 168 supplied certificates on the same 243 words. No search for new optima. |

Every module has a local `inputs` directory, separate reference records under `expected` and an entry point in `run.py`. Inputs describe the stated experiments. Modifying them does not create a validated extension. Regeneration writes only to a new directory. No command updates a reference record. The stored records are regression targets. The independent enumeration, interval comparisons, primal and dual feasibility checks and finite decoding tests are the sources of numerical evidence.

The main entry point reads the files listed in SHA256SUMS.txt. The paper, its source, earlier working materials, the optional drawings and any online service are unnecessary for replay.
