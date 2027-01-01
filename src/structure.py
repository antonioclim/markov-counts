"""Check local contrasts and translations of integer boxes.

The contrast tests cover every boundary context on alphabets of size three,
four and five. The translation tests include exact observations and grids
with a range of offsets, widths and signed coefficients.
"""

from itertools import product, permutations
from collections import defaultdict
import json


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def basis(n):
    """Construct the contrasts for each choice of the four boundary letters."""
    letters = range(n)
    nz = range(1, n)
    size = n*n
    unit = [tuple(int(i == j) for i in range(size)) for j in range(size)]
    count, largest, alternatives = 0, 0, 0
    for a, b, c, d in product(letters, repeat=4):
        def f(i, j, k):
            # The central triple varies while the boundary remains fixed.
            seq = a, b, i, j, k, c, d
            v = [0]*size
            for z in range(5):
                x, y, w = seq[z:z+3]
                if x:
                    v[x-1] += 1
                    if y:
                        v[n-1+(x-1)*(n-1)+y-1] += 1
                if x == w:
                    v[size-n+x] += 1
            return v

        def dif(u, v, w, t):
            return tuple(i+j-k-l for i, j, k, l in zip(u, v, w, t))

        o = f(0, 0, 0)
        cols = [dif(f(i, 0, 0), o, o, o) for i in nz]
        check(all(col[:n-1] == unit[i][:n-1] for i, col in enumerate(cols)), 'first columns')
        for i, j in product(nz, repeat=2):
            col = dif(f(i, j, 0), o, f(i, 0, 0), f(0, j, 0))
            check(col == unit[len(cols)], 'adjacent contrast')
            cols.append(col)
        for i in letters:
            for j, k in permutations([q for q in letters if q != i], 2):
                col = dif(f(i, 0, i), f(j, 0, k), f(i, 0, k), f(j, 0, i))
                check(col == unit[len(cols)], 'last contrast')
                alternatives += 1
            cols.append(col)
        # H = U - I. Non-zero entries can only have row >= n-1, col < n-1.
        for r in range(size):
            largest = max(largest, sum(abs(col[r]) for col in cols))
            for j, col in enumerate(cols):
                if col[r] != int(j == r):
                    check(r >= n-1 > j, 'square zero')
        count += 1
    return dict(contexts=count, norm=largest, final_choices=alternatives)


def boxes():
    """Test the shift of a box after reducing a displacement to a residue."""
    # Synthetic integral centres and deliberately large coefficients.
    trials = collisions = bad = both = 0
    for ell in (1, 2):
        centres = [(11, -13), (37, -2), (-9, 55)]
        for row, tau, origin in product(((3, -7), (10**12+39, 10**12+37), (0, 0), (-13, 9)),
                                      (0, 1, 7, 10**13), (-17, 0, 20)):
            def val(v):
                return sum(i*j for i, j in zip(row, v))

            def label(v):
                return val(v) if not tau else (val(v)-origin)//tau

            for c in centres:
                images = defaultdict(list)
                for x, y in product(range(-2*ell, 2*ell+1), repeat=2):
                    images[label((c[0]+x, c[1]+y))].append((c, (x, y)))
                for k in (c, (c[0]+2, c[1]-1), (c[0]-3, c[1]+2), (c[0]+1, c[1]+2)):
                    for x, y in product(range(-2*ell, 2*ell+1), repeat=2):
                        trials += 1
                        tag = label((k[0]+x, k[1]+y))
                        for _, (p, q) in images.get(tag, ()):
                            # Split the difference into a multiple of the
                            # box width and a residue in the centred box.
                            w = 2*ell+1
                            h = tuple(((u+ell)//w)*w for u in (x-p, y-q))
                            b = (x-p-h[0], y-q-h[1])
                            check(max(map(abs, b)) <= ell, 'residue')
                            lhs = val((k[0]+b[0], k[1]+b[1]))
                            target = val((c[0]-h[0], c[1]-h[1]))
                            check(abs(lhs-target) <= tau, 'translation')
                            bad += abs(lhs-val((c[0]+h[0], c[1]+h[1]))) > tau
                            collisions += 1
            if tau:
                for start in range(-4, 5):
                    a = start*tau+origin
                    labels = {(x-origin)//tau for x in (a, a+tau, a+2*tau)}
                    check(len(labels) == 3, 'half-open grids')
                    both += 1
    check(bad > 0, 'wrong sign must fail')
    return dict(queries=trials, matching_offsets=collisions, wrong_sign=bad,
                three_cell_examples=both)


if __name__ == '__main__':
    print(json.dumps(dict(contexts={n: basis(n) for n in (3, 4, 5)}, bands=boxes()),
                     sort_keys=True, indent=2))
