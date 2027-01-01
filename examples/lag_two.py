"""Compare the transition table and lag-two record of one or more paths.

Each path is a string of at least three digits drawn from 1, 2 and 3.
With no arguments, the example uses the two paths in Figure 1.
"""

import argparse
import json


def observation(word):
    """Count prefix edges and all lag-two matches in chronological order."""
    if len(word) < 3 or set(word) - set("123"):
        raise ValueError("A path needs at least three digits, each in {1, 2, 3}.")

    # Every window has one edge in the target and one possible coincidence.
    edges = []
    matches = [0, 0, 0]
    for first, middle, last in zip(word, word[1:], word[2:]):
        edges.append(first + middle)
        if first == last:
            matches[int(first) - 1] += 1
    return {
        "path": word,
        "sorted_edges": "".join(sorted(edges)),
        "vector": matches,
        "weighted": 141 * matches[0] + 120 * matches[1] + 1880 * matches[2],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", default=["1121121", "1112121"])
    args = parser.parse_args()
    try:
        results = [observation(word) for word in args.paths]
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
