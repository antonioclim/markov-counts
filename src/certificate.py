"""Certify the finite arithmetic for path and table codes at two transitions.

All masses are integer numerators under one denominator per law. For the
continuum, the program checks the constants and the coefficient identities
in the proof. The uniform bounds over all kernels rely on the analytic argument.
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

S = (40, 47, 3)
p1, p2, p3 = (F(s, 90) for s in S)
a, eps, low = F(1, 40), F(59, 400), F(219977, 2256000)
n = 5640
D = 90 * n**3
kernels = {
    "0": ((2820, 2679, 141), (2058, 3351, 231), (5358, 141, 141)),
    "A": ((1880, 3619, 141), (3191, 2218, 231), (141, 5358, 141)),
    "B": ((3760, 1739, 141), (1591, 3818, 231), (141, 5358, 141)),
}
states = range(3)
words = list(product(states, repeat=4))
core = [w for w in words if 2 not in w[:3]]


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def digits(w):
    return "".join(str(i + 1) for i in w)


def table(w):
    """Represent a table by its two directed edges in lexicographic order."""
    return "".join(sorted((digits(w[:2]), digits(w[1:3]))))


def counts(w):
    return tuple(sum(w[j] == w[j+2] == i for j in (0, 1)) for i in states)


def label(w):
    return sum(s * c for s, c in zip((141, 120, 1880), counts(w)))


def masses(q, denominator):
    check(all(sum(row) == denominator and min(row) >= a * denominator for row in q),
          "row constraints")
    check(all(sum(S[i] * q[i][j] for i in states) == S[j] * denominator
              for j in states), "stationarity")
    out = {w: S[i] * q[i][j] * q[j][k] * q[k][ell]
           for w in words for i, j, k, ell in [w]}
    check(sum(out.values()) == 90 * denominator**3, "mass")
    return out


def grouped(prob, observation):
    rows = {}
    for w in words:
        rows.setdefault(observation(w), Counter())[table(w)] += prob[w]
    return rows


def success(rows, k, omit=None):
    return sum(sum(sorted((m for b, m in row.items() if (h, b) != omit),
                          reverse=True)[:k]) for h, row in rows.items())


def fixed_lower():
    """Find the smallest worst-case loss across the ten forced omissions."""
    clique = ("1112", "1121", "1222", "2122", "1221")
    # Keep only incidences on rows with at least two clique vertices.
    cells = {(label(w), table(w)) for w in words if table(w) in clique}
    sizes = Counter(h for h, b in cells)
    edges = sorted((h, b) for h, b in cells if sizes[h] > 1)
    check(Counter(h for h, b in edges) == {0: 4, 120: 3, 141: 3}, "incidences")
    hits = {b: {h for h, x in edges if x == b} for b in clique}
    check(all(hits[b] & hits[c] for b, c in combinations(clique, 2)), "clique")
    # Every assignment of four symbols to five tables produces a conflict.
    tested = 0
    for colours in product(range(4), repeat=5):
        used = set()
        for h, b in edges:
            cell = (h, colours[clique.index(b)])
            if cell in used:
                break
            used.add(cell)
        else:
            raise ArithmeticError("collision missing")
        tested += 1
    rows = {name: grouped(masses(q, n), label) for name, q in kernels.items()}
    risk = {f"{h}/{b}": {key: D - success(row, 4, (h, b))
                         for key, row in rows.items()} for h, b in edges}
    worst = {k: [max(r, key=r.get), max(r.values())] for k, r in risk.items()}
    lower = F(min(m for law, m in worst.values()), D)
    check(lower == F(108088159, 730944000), "fixed omission")
    # A weaker test permits a different omission for each law.
    weak = max(min(row[name] for row in risk.values()) for name in rows)
    check(weak < D * eps, "order of decisions")
    return dict(denominator=D, assignments=tested, omissions=risk, maxima=worst,
                lower=lower, changing_omission_insufficient=True)


def exercise(assignment, size, key=table, observation=label, prefer=None):
    """Build the decoder on required inputs, then test all 81 words."""
    check(set(assignment) == {key(w) for w in core}, "assignment coverage")
    sent = {w: assignment.get(key(w), 1) for w in words}
    check(all(type(c) is int and 1 <= c <= size for c in sent.values()), "symbol range")
    alphabet = set(sent.values())
    check(alphabet == set(range(1, size + 1)), "alphabet coverage")
    decoder = {}
    for w in core:
        b = table(w)
        cell = observation(w), sent[w]
        if cell in decoder and decoder[cell] != b:
            check(cell == (141, 3) and prefer in (b, decoder[cell]), "decoder collision")
            decoder[cell] = prefer
        else:
            decoder[cell] = b

    # A missing cell means failure. Tables from prefixes visiting state 3
    # are never decoder outputs. Each such prefix uses the default message.
    misses = []
    for w in words:
        recovered = decoder.get((observation(w), sent[w]))
        if w in core:
            if recovered != table(w):
                misses.append(digits(w))
        else:
            check(sent[w] == 1 and recovered != table(w), "default message")
    return len(alphabet), misses


def prefix(w):
    return digits(w[:3])


def codes():
    """Compare the alphabet sizes and recover the lost words for rules I and II."""
    check(len(words) == 81 and len(core) == 24 and len({table(w) for w in words}) == 24,
          "path support")
    check(len({counts(w) for w in words}) == len({label(w) for w in words}) == 10,
          "label support")
    five = dict(zip(("2122", "1112", "1121", "1222", "1221", "2222", "1111"),
                    (1, 2, 3, 4, 5, 2, 1), strict=True))
    check(len(five) == 7 and set(five) == {table(w) for w in core}, "seven tables")
    # The sorted table 1221 can arise from either prefix 121 or prefix 212.
    path = {prefix(w): five[table(w)] if table(w) != "1221" else (4 if w[0] == 0 else 3)
            for w in core}
    seven = {b: i for i, b in enumerate(sorted(five), 1)}
    assignments = dict(table_fixed=five, path=path, constant_or_w3=seven)
    fixed = exercise(five, 5)
    check(not fixed[1], "table colours")
    informed = exercise(path, 4, key=prefix)
    check(not informed[1], "path colours")
    constant = exercise(seven, 7, observation=lambda w: 0)
    third = exercise(seven, 7, observation=lambda w: counts(w)[2])
    check(constant == third and not constant[1], "table index")
    sizes = dict(table_fixed=fixed[0], path=informed[0], constant_or_w3=constant[0])

    laws = {"I": (2, 3, 4, 1, 3, 4, 1), "II": (2, 4, 3, 1, 3, 4, 1)}
    lost = {}
    for name, colours in laws.items():
        check(len(colours) == len(five), "rule length")
        assignment = dict(zip(five, colours, strict=True))
        assignments[name] = assignment
        used, misses = exercise(assignment, 4, prefer="1221")
        check(used == sizes.setdefault("table_shared", used), "shared alphabet")
        check(len(misses) == 1, "loss count")
        lost[name] = misses[0]
    check(lost == {"I": "1121", "II": "2111"}, "lost words")
    return sizes, assignments, lost


def upper(lost):
    """Check the mixture certificate for a common random choice of rule."""
    # Evaluate the affine upper bound on the rare-state probability at x = a.
    check(-2 + a + a*p3/p2 < 0 and p2 >= p1, "rare slope")
    bound = p3*(3 - 2*a - a*(1-a) - a*(p3*(1-a) - a*(1-p3))/p2)
    check(bound == low, "rare bound")
    lam = F(47, 87)
    check(0 < lam < 1 and lam*p1 == (1-lam)*p2, "mixture weights")
    for name, q in kernels.items():
        prob = masses(q, n)
        rare = F(D - sum(prob[w] for w in core), D)
        check(rare <= low and (name != "0" or rare == low), "rare mass")
        u, v, t = F(q[0][0], n), F(q[0][1], n), F(q[1][0], n)
        loss = {s: F(sum(prob[w] for w in core if digits(w) == x), D)
                for s, x in lost.items()}
        check(loss == {"I": p1*u*v*t, "II": p2*t*u*u}, "lost mass")
        check(lam*loss["I"] + (1-lam)*loss["II"] == lam*p1*u*t*(u+v),
              "averaging")
    # Stationarity implies t <= (p1/p2)(1-u). Also u+v <= 1-a.
    result = low + lam*p1**2*(1-a)/(4*p2)
    check(result == F(28913999, 196272000), "mixed bound")
    return result


def main():
    det = fixed_lower()
    sizes, assignments, lost = codes()
    mixed = upper(lost)
    independent = masses((S, S, S), 90)
    path3 = success(grouped(independent, label), 3)
    w36 = success(grouped(independent, lambda w: counts(w)[2]), 6)
    check((path3, w36) == (48466102, 53647560), "list bounds")
    check(low < mixed < eps < det["lower"] < 1 - F(max(path3, w36), 90**4),
          "separation")
    result = dict(fixed=det, lost_words=lost, shared_upper=mixed, target=eps,
                  rare_bound=low, independent=dict(denominator=90**4,
                  three_weighted=path3, six_w3=w36), required_words=len(core),
                  alphabet=sizes, assignments=assignments)
    print(json.dumps(result, indent=2, sort_keys=True, default=str))


if __name__ == "__main__":
    main()
