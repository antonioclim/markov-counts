# Release notes

## 2.0.0

This major version studies how access to the order of states changes the number of messages needed to reconstruct a transition table. It also examines a distinct comparison between deterministic coding and coding with shared randomness.

- The worked example keeps the two paths from version 1.0.0 and evaluates their weighted coincidence counts.
- Six programs generate exact reference records. An additional calculation based on runs of alternating positions checks the number of attainable observations at every length from 1 to 47 transitions.
- The verifier checks the file inventory, compares fresh calculations with the reference records and exercises 32 deliberate errors. It distinguishes counts of label assignments from counts of distinct labelled graphs.
- Source, examples, results and independent tests are in separate directories. The command line, model parameters and JSON fields differ from those in version 1.0.0.

## Reproducing earlier results

Use the [1.0.0 release](https://github.com/antonioclim/markov-counts/releases/tag/v1.0.0) or its [Zenodo archive](https://doi.org/10.5281/zenodo.25667868) for the uniform example, the zero-error decoder, quantised records, interval designs and the corresponding negative controls. Follow the instructions in that archive. The two versions answer different questions and their numerical outputs cannot be interchanged.
