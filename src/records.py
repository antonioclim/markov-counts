"""Count attainable observations and check the geometry of the weighted record.

A bit set represents the possible vectors of lag-two matches for each final
pair of states. The geometric calculations use rational arithmetic. The tests
of the zero sets cover integer points in a finite box.
"""

from fractions import Fraction as F
from itertools import product
from math import comb
import json


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def records():
    """Count distinct images for each length from one to 47 transitions."""
    # Each final pair has a bit set indexed by the base-48 representation
    # of the three counts. Bitwise OR takes unions. A left shift increments
    # one count. Since each count is at most 47, there is no carry.
    radix = 48
    states = range(3)
    pairs = list(product(states, repeat=2))
    q = {p: 1 for p in pairs}
    weight = (141, 120, 1880)
    results = {}
    for t in range(1, 48):
        h = {p: 0 for p in pairs}
        for (i, j), f in q.items():
            for k in states:
                h[j, k] |= f << (radix**i if k == i else 0)
        q = h
        if t == 1:
            check(all(z & 1 for z in q.values()), "zero conditional")
        allbits = 0
        for bitfield in q.values():
            allbits |= bitfield
        cells = set()
        buf = allbits.to_bytes((allbits.bit_length()+7)//8, 'little')
        for r, y in enumerate(buf):
            while y:
                bit = y & (-y)
                ind = 8*r+bit.bit_length()-1
                cells.add((ind%radix, (ind//radix)%radix, ind//radix**2))
                y -= bit
        check(all(sum(x) <= t for x in cells), 'radix')
        labels = {w: sum(i*j for i, j in zip(weight, w)) for w in cells}
        e1 = len(set(labels.values()))
        e2 = len({(c, w[2]) for w, c in labels.items()})
        e3 = len(cells)
        if t == 2:
            check(e3 == 10, 'two transitions')
        check((e1 < e2) == (t >= 40) and (e2 < e3) == (t >= 47), 'first differences')
        results[t] = [e1, e2, e3]
    x, y, z, d = (0, 0, 0), (1, 0, 0), (40, 0, 0), (0, 47, 0)
    check(all(w in cells for w in (x, y, z, d)), 'witnesses')

    def pair(w):
        return labels[w]//2, w[2]//2

    def full(w):
        return tuple(n//2 for n in w)

    check(pair(x) != pair(y) and full(x) == full(y), 'grid A')
    check(pair(z) == pair(d) and full(z) != full(d), 'grid B')
    check(all(141*i+120*j+1880*k == 0 and k%3 == 0
              for i, j, k in [(-40, 0, 3), (40, -47, 0)]), 'integer differences')
    return dict(image_sizes=results, attainable_at_47=e3, ambient=comb(50, 3),
                grids=[(w, pair(w), full(w)) for w in (x, y, z, d)])


def det(x):
    """Evaluate a three-by-three determinant by cofactor expansion."""
    return sum(x[0][j]*(x[1][(j+1)%3]*x[2][(j+2)%3]-x[1][(j+2)%3]*x[2][(j+1)%3]) for j in range(3))


def geometry():
    """Test the coordinate transform, integer lifts and two zero sets."""
    p = tuple(F(i, 90) for i in [40, 47, 3])
    sigma = (141, 120, 1880)
    check(all(i*j == F(188, 3) for i, j in zip(p, sigma)), 'reciprocal')
    # Columns prior to normalisation in the weighted inner product.
    first = (-1, -1, 29)
    second = (47, -40, 0)

    def inner(a, b):
        return sum(c*x*y for c, x, y in zip(p, a, b))

    check(inner(first, second) == inner((1, 1, 1), first) ==
          inner((1, 1, 1), second) == 0, 'orthogonality')
    f = inner(first, first)
    g = inner(second, second)
    # Third input coordinate = V/sqrt(f*g). No floating-point radicals.
    M = [[r*r*(a*a/f+b*b/g), r*r*(a*a/f-b*b/g), 2*r*r*a*b]
         for r, a, b in zip(p, first, second)]
    check([sum(a*r[j] for a, r in zip(sigma, M)) for j in range(3)] == [F(376, 3), 0, 0], 'trace')
    check(M[2] == [F(29, 900), F(29, 900), 0], 'third coordinate')
    squared = det(M)**2/(f*g)
    check(squared == F(188**2*141, 820125**2) > 0, 'determinant')
    bound = sum(1/x for x in p)*F(2, 1000)**2
    check(bound < F(12, 1000)**2 and 2*F(12, 1000) < F(1, 4), 'regularity')
    check(sum(r*a for r, a in zip(sigma, (-19, -9, 2))) == 1, 'lift one')
    check(-17*141+20*120 == 3, 'lift two')
    # Test both zero sets, including the skew part of X^2.
    outcomes = {}
    for t, x, y, z in product(range(-6, 7), repeat=4):
        X = ((t+x, y+z), (y-z, t-x))
        mat = tuple(tuple(sum(X[i][k]*X[k][j] for k in range(2))
                          for j in range(2)) for i in range(2))
        A = t*t+x*x+y*y-z*z
        U, V = 2*t*x, 2*t*y
        check((mat[0][0], mat[1][1], mat[0][1]+mat[1][0]) == (A+U, A-U, 2*V), 'symmetric part')
        n1 = t == 0 and x*x+y*y == z*z
        n2 = x == y == 0 and t*t == z*z
        check((A == U == V == 0) == (n1 or n2) and (mat == ((0, 0), (0, 0))) == n1, 'zero loci')
        tag = 'square_zero' if n1 else 'skew_only' if n2 else 'trace_only' if A == 0 else 'other'
        outcomes[tag] = outcomes.get(tag, 0)+1
    return dict(determinant_squared=squared, bound_squared=bound, zero_tests=outcomes)


if __name__ == '__main__':
    print(json.dumps(dict(observations=records(), geometry=geometry()),
                     indent=2, sort_keys=True, default=str))
