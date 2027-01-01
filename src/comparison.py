"""Compute exact list bounds and attainable error probabilities at independence.

The first calculation compares two words with the same transition table.
The second groups the 81 four-letter words under each observation and
compares the four highest masses with the next admissible replacement.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def observe(word):
    """Return the sorted prefix edges and the four records E0 to E3."""
    # The last state contributes to the lag-two record alone.
    table = "".join(sorted(word[i:i+2] for i in range(len(word) - 2)))
    hits = Counter(a for a, b in zip(word, word[2:]) if a == b)
    w = tuple(hits[a] for a in "123")
    h = sum(k * v for k, v in zip((141, 120, 1880), w))
    return table, (0, h, (h, w[2]), w)


def illustration():
    """Evaluate the two paths in Figure 1 using the same counting rule."""
    result = {}
    for word in ("1121121", "1112121"):
        table, (_, h, _, w) = observe(word)
        require(table == "1111121221", "prefix edges")
        result[word] = dict(sorted_edges=table, vector=w, weighted=h)
    require([row["vector"] for row in result.values()] == [(2, 0, 0), (3, 1, 0)],
            "figure counts")
    return result


def joint(kernel):
    """Tabulate joint masses as integer numerators under one denominator."""
    weights = (40, 47, 3)
    scale = sum(kernel[0])
    denominator = 90 * scale**3
    require(all(sum(r) == scale and min(r) * 40 >= scale for r in kernel),
            "row constraints")
    require(tuple(sum(a * b for a, b in zip(weights, col)) for col in zip(*kernel))
            == tuple(k * scale for k in weights), "stationarity")
    groups = [defaultdict(Counter) for _ in range(5)]
    for i, j, k, l in product(range(3), repeat=4):
        word = "".join("123"[a] for a in (i, j, k, l))
        table, records = observe(word)
        mass = weights[i] * kernel[i][j] * kernel[j][k] * kernel[k][l]
        for rows, label in zip(groups, records + (records[-1][2],)):
            rows[label][table] += mass
    for rows in groups:
        require(sum(sum(row.values()) for row in rows.values()) == denominator, "mass")
    require([len(rows) for rows in groups] == [1, 10, 10, 10, 3], "labels")
    return groups, denominator


def best(groups, size):
    """Sum the largest size entries at each label, allowing arbitrary lists."""
    return sum(sum(sorted(row.values(), reverse=True)[:size]) for row in groups.values())


def price():
    # The independent source and the rare-state witness have different denominators.
    J = ((40, 47, 3),) * 3
    Q0 = ((940, 893, 47), (686, 1117, 77), (1786, 47, 47))
    (empty, h, pair, full, rare), d = joint(J)
    (boundary, *_), d0 = joint(Q0)
    require(d == 90**4, "independent units")
    require(best(h, 4) == best(pair, 4) == best(full, 4) == 59403942, "list size four")
    require(best(h, 3) == 48466102 and best(rare, 6) == 53647560, "exclusions")
    e0 = 1 - Fraction(best(empty, 7), d)
    left = 1 - Fraction(best(boundary, 7), d0)
    require(e0 == Fraction(2611, 27000) and left == Fraction(219977, 2256000),
            "coarse endpoint")
    inside = min(m for t, m in boundary[0].items() if "3" not in t)
    outside = max(m for t, m in boundary[0].items() if "3" in t)
    require((Fraction(inside, d0), Fraction(outside, d0)) ==
            (Fraction(343, 3600), Fraction(1463, 72000)), "boundary separation")
    # A rank gap is the minimum extra loss from dropping the fourth table.
    ranked = {y: sorted(row.values(), reverse=True)[:5] for y, row in h.items()}
    supports = {y: set(sorted(h[y], key=h[y].get, reverse=True)[:4]) for y in (0, 120, 141)}
    gaps = {y: ranked[y][3] - ranked[y][4] for y in supports}
    require(gaps == {0: 3269320, 120: 3576371, 141: 2590400}, "fourth to fifth")
    vertices = sorted(set.union(*supports.values()))
    cliques = [s for s in combinations(vertices, 5)
               if all(any(a in r and b in r for r in supports.values())
                      for a, b in combinations(s, 2))]
    require(("1112", "1121", "1221", "1222", "2122") in cliques, "five conflicts")
    right = Fraction(d - best(h, 4) + min(gaps.values()), d)
    require(left < Fraction(1, 10) < right == Fraction(4398229, 32805000),
            "price interval")
    require(Fraction(59, 400) < 1 - Fraction(max(best(h, 3), best(rare, 6)), d),
            "small alphabets")
    # An explicit four-colouring attains the upper endpoint at independence.
    classes = ("1222 1111 2332 3333", "2122 1331", "1112 1221 1332", "1121 2222 2331")
    colours = {b: i for i, tables in enumerate(classes) for b in tables.split()}
    achieved = sum(max((m for t, m in row.items() if colours.get(t, 0) == c), default=0)
                   for row in h.values() for c in range(4))
    require(Fraction(d - achieved, d) == right, "attainment at independence")
    return dict(denominator=d, weighted_ranks=ranked, gaps=gaps,
                joint_range=[left, right], singleton_lower=e0, attainment=achieved,
                best_success={name: best(group, k) for name, group, k in
                              (("empty_7", empty, 7), ("w3_6", rare, 6),
                               ("weighted_3", h, 3), ("weighted_4", h, 4))})


if __name__ == "__main__":
    print(json.dumps(dict(illustration=illustration(), price=price()),
                     indent=2, sort_keys=True, default=str))
