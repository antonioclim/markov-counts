# Exhaustive table coding at length five

The target counts the first five transitions of a seven-symbol word on states 1, 2 and 3. Under uniform masses and exact observation the integer label y, the number of two-step returns, determines H = (3y − 5)/(5√2) and conversely. Every word has positive probability for the strictly positive family in the paper. A zero-error demonstration can therefore check each word without selecting a kernel or assigning path weights.

Construct the set of possible labels for each table. Sort the tables by decreasing number of compatible labels, then lexicographically by their row-major counts. Assign the smallest positive symbol unused at every compatible label. The table sender looks up one symbol without seeing the label. The decoder uses only the symbol and y. This is a fixed deterministic map with one alphabet.

The largest fibre contains 249 tables at y = 2. At zero error each needs a distinct symbol for this label. Greedy assignment uses exactly this many symbols on this instance. This equality is checked on all 2,187 words, with the transition table independently reconstructed from two-character substrings. The construction provides no general optimality guarantee for greedy colouring. The two words in the introduction use symbol 18 under this particular ordering. Their labels are 2 and 4.

The following demonstration runs from the software root. The input word is used to form the two observations. Each side then receives only its own arguments.

```sh
python3 -IB -c "import sys; sys.path.insert(0,'.'); from coding.run import build,observe,encode,decode; c,d=build(5); n,r=observe('1121121'); m=encode(n,c); print(m,decode(sum(r),m,d))"
```

The exported decoder.csv lists all 825 used pairs. Columns after the label and message are n11, n12, n13, n21, n22, n23, n31, n32 and n33. The public entry point validates the length-five fixture. The small helper build accepts integer lengths 1 to 6 solely to bound enumeration.
