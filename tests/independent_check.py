"""Check the attainable images of the three exact observations.

A word of length T + 2 splits into two subsequences of alternating
positions. Within each subsequence a coincidence at lag two becomes an
ordinary repeat. Counting runs removes any need to propagate the last
two symbols of the full word. This calculation uses no path probabilities.
All three states are allowed and all transitions have positive probability.
"""

from itertools import product
import json
from math import comb
from pathlib import Path


def heights(steps):
    """For each feasible pair of repeat counts, return the largest third.

    Given counts (x, y, z), compression of runs leaves exactly
    steps + 1 - x - y - z symbols. There must be a run for each state
    with a positive count. This is sufficient: start with those states in
    any order, fill any spare positions with symbols distinct from their
    predecessor, then restore each state's repeats in one of its runs.
    With all counts zero one may start anywhere and alternate two states.

    Feasibility is therefore closed under decreasing any count. For fixed
    x and y the third counts form an interval starting at zero.
    """
    top = {}
    for x in range(steps + 1):
        for y in range(steps + 1 - x):
            spare = steps + 1 - x - y - int(x > 0) - int(y > 0)
            if spare >= 0:
                # A non-zero z needs one run of its own.
                top[x, y] = max(0, spare - 1)
    return top


def vectors(length):
    """Add the two independent run profiles and interleave the subsequences."""
    a = heights(length // 2)
    b = heights(length - length // 2)
    upper = {}
    for (x, y), z in a.items():
        for (u, v), w in b.items():
            pair = x + u, y + v
            # The sum of two integer intervals starting at zero is another
            # such interval. Their union over all splits has the largest end.
            upper[pair] = max(upper.get(pair, 0), z + w)
    return {(x, y, z) for (x, y), m in upper.items() for z in range(m + 1)}


def direct(length):
    """Enumerate short words to check the run criterion independently."""
    images = set()
    for word in product(range(3), repeat=length + 2):
        matches = [u for u, v in zip(word, word[2:]) if u == v]
        images.add(tuple(matches.count(i) for i in range(3)))
    return images


def check():
    source = Path(__file__).resolve().parents[1] / 'results' / 'records.json'
    data = json.loads(source.read_text(encoding='utf-8'))['observations']
    stored = data['image_sizes']
    if set(stored) != {str(t) for t in range(1, 48)}:
        raise ValueError('Expected every length from 1 to 47')
    for t in range(1, 48):
        support = vectors(t)
        if t <= 7 and support != direct(t):
            raise ArithmeticError(f'Run criterion fails at T = {t}')
        labels = {(141 * x + 120 * y + 1880 * z, z) for x, y, z in support}
        sizes = [len({h for h, z in labels}), len(labels), len(support)]
        row = stored[str(t)]
        if row != sizes or any(type(n) is not int for n in row):
            raise ValueError(f'Incorrect image sizes at T = {t}')
        if (sizes[0] < sizes[1]) != (t >= 40) or (sizes[1] < sizes[2]) != (t >= 47):
            raise ArithmeticError(f'Unexpected refinement at T = {t}')
    for key, value in (('attainable_at_47', len(support)), ('ambient', comb(50, 3))):
        if type(data[key]) is not int or data[key] != value:
            raise ValueError(f'Incorrect count for {key}')
    print('PASS 141 image sizes via alternating runs')


if __name__ == '__main__':
    check()
