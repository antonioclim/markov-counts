# Reproduction protocol

## Environment and inputs

The reference run used CPython 3.12.16 on Linux. Python 3.10 or later and its standard library are the only computational requirements. No installation step is needed. The scripts use constructed integer, rational and algebraic inputs. The certificate files are supplied with the programs. An independent optimisation solver is unnecessary for verifying primal and dual feasibility and equality of the objectives.

Use a clean checkout or extract the versioned archive into an empty directory. Check its SHA-256 against a separately obtained digest before running code. A manifest stored with the data detects accidental changes but cannot identify its publisher. The root check includes hidden files and ignores only the top-level Git administrative entry. A desktop application that adds files can invalidate the check. Extract a clean copy if this occurs.

## Order of checks

1. Run `python3 -IBS check.py` to validate the file set and contents. Run `python3 -IBS examples/paths.py` to trace the two encodings in the introduction.
2. Run `python3 -IBS software/verify.py` for the four core modules. This run omits the certificate experiment.
3. Run `python3 -IBS check.py --replay` for the complete experiment and repeat with `python3 -IBS -O check.py --replay` to check the optimised interpreter. Both runs compare the output files in a temporary directory. The 138 negative tests include the 108 core tests.
4. To keep the full output run `python3 -IBS software/verify.py --certificates --output ../verified-results`. The destination must be new. A nonzero process exit status indicates failure.

The complete output has six JSON files, two CSV tables and a manifest. Read rational strings as exact fractions and keep large integers intact. Import CSV columns as text to prevent automatic date conversion. Values in the last eight columns of the factor table are counts. The decoder uses row-major table coordinates. The [certificate protocol](software/certificates/README.md) distinguishes configuration counts from path probabilities.

## Extending a calculation

Keep a clean reference copy. Use a separate working copy for a new instance. Start with the small enumeration or the exact bounds in the module concerned. Document the changed input, assumptions, coding convention and treatment of ties. Compare against an independent enumeration or a separate certificate. Report any failure of the original bounds. Replacing the stored records with fresh program output alone would remove the independent comparison. Keep the new results apart from this edition.
