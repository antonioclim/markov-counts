"""Theorem 2. Unnormalised masses as in Table I. Compute the weighted sum F."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from .design import require


def counts(r):
    # Kernels of x+y+z, x+y+z/sqrt(2) and x+y/sqrt(2)+z/sqrt(3).
    return 3*r*(r+1)+1, 2*r+1, 1


def exact_checks():
    for r in range(1, 14):
        hits = [0]*3
        for x, y, z in product(range(-r, r+1), repeat=3):
            hits[0] += x+y+z == 0
            hits[1] += x+y == z == 0
            hits[2] += x == y == z == 0
        require(tuple(hits) == counts(r), 'exact slab count')
    return 39


def exact_sums(cutoffs):
    rows = []
    h, g = Q(0), Q(0)
    for j in range(1, max(cutoffs)+1):
        h += Q(1, j)
        g += Q(1, j*j)
        if j not in cutoffs:
            continue
        length = j*j
        base = counts(length)
        totals = [Q(0)]*3
        for s in range(1, j+1):
            for r, value in enumerate(counts(s*length)):
                totals[r] += Q(value, base[r]*s*s)
        require(totals == [(3*j*length**2+3*length*h+g)/base[0],
                           (2*length*h+g)/base[1], g], 'weighted sums')
        require(Q(2, 3)*h <= totals[1] <= h, 'harmonic bounds')
        rows.append(dict(T=j**4, L=length, J=j, rank_one=str(totals[0]),
                         rank_two=str(totals[1]), rank_three=str(totals[2])))
    return rows


def nonnegative(x, y):
    """Sign test for x+y sqrt(2)."""
    return (x >= 0 or x*x <= 2*y*y) if y >= 0 else (x >= 0 and x*x >= 2*y*y)


def direct(r, d):
    total = 0
    for x, y, z in product(range(-r, r+1), repeat=3):
        m, n = 2*x+2*y+z, x+y+z
        total += nonnegative(1-d*m, -d*n) and nonnegative(1+d*m, d*n)
    return total


def sequence_counts(d, radii):
    # b=(2+sqrt(2),2+sqrt(2),1+sqrt(2)), |b.z| <= 1/d.
    # Given z3=c, x+y must be the nearest integer to -c/sqrt(2).
    # Opposite c gives the reflected solutions. At a fixed a=x+y the
    # multiplicity is 2R+1-|a|. Accumulate this affine formula as R grows.
    slope, offset, c = 0, 0, 0
    out = []
    for r in radii:
        while c <= r:
            floor_value = isqrt(c*c//2)
            for a in (-floor_value, -floor_value-1):
                m, n = d*(2*a+c), d*(a+c)
                # Compare |m+n sqrt(2)|^2 with 1 independently of direct().
                if nonnegative(1-m*m-2*n*n, -2*m*n):
                    multiplicity = 1 if c == 0 else 2
                    slope += multiplicity
                    offset += multiplicity*abs(a)
            c += 1
        out.append((2*r+1)*slope-offset)
    return out


def finite_checks():
    radii = [1, 2, 4, 8, 12]
    ds = [1, 2, 3, 7, 9, 16, 32, 64]
    for d in ds:
        require([direct(r, d) for r in radii] == sequence_counts(d, radii),
                'finite slab count')
    return len(radii)*len(ds)


def weighted(c):
    rows = []
    for j, power in product(c['finite_cutoffs'], c['powers']):
        d, length = j**power, j*j
        a = sequence_counts(d, range(length, (j+1)*length, length))
        total = sum(Q(x, a[0]*s*s) for s, x in enumerate(a, 1))
        rows.append(dict(m=j, T=j**4, L=length, J=j,
                         denominator_of_delta=d, F_exact=str(total)))
    return rows
