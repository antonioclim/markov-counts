"""Reconstruct the omission bound from three-letter prefixes.

For each prefix, accumulate the mass of last letters that match the middle
letter and the complementary mass. This avoids enumerating all four-letter
words and gives a separate check on the order of the two decisions.
"""

from collections import Counter, defaultdict
from itertools import product, combinations_with_replacement
from fractions import Fraction
import json


def verify(test, message):
    if not test:
        raise ArithmeticError(message)


weights = (141, 120, 1880)
initial = (40, 47, 3)
floor = 141
den = 90 * 5640**3


def construct(u, z):
    """Recover a stationary integer matrix from the two outer rows."""
    # In each outer row, the third entry equals the lower bound.
    first = (u, 5640 - u - floor, floor)
    last = (z, 5640 - z - floor, floor)
    middle = [5640*m - 40*i - 3*j for m, i, j in zip(initial, first, last)]
    verify(all(m % 47 == 0 for m in middle), 'integer matrix')
    P = (first, tuple(m//47 for m in middle), last)
    verify(all(sum(row) == 5640 and min(row) >= floor for row in P), 'entry floor')
    return P


def as_edges(t):
    """Convert a row-major transition table to a sorted string of edges."""
    return ''.join(f'{1+i//3}{1+i%3}'*a for i, a in enumerate(t))


def rows(P):
    """Group joint masses by the weighted record and the prefix table."""
    m = defaultdict(Counter)
    for i, j, k in product(range(3), repeat=3):
        t = [0]*9
        t[3*i+j] += 1
        t[3*j+k] += 1
        b = tuple(t)
        h = weights[i] * int(i == k)
        value = initial[i]*P[i][j]*P[j][k]
        same = P[k][j]
        m[h+weights[j]][b] += value*same
        m[h][b] += value*(5640-same)
    verify(sum(sum(v.values()) for v in m.values()) == den, 'probability total')
    verify(len(m) == 10 and len(set().union(*m.values())) == 24, 'support')
    return m


def list_error(row, K):
    """Compute the mass outside the best list of length K in a single row."""
    # Evaluate the capped expression at each breakpoint, including zero.
    x = sorted(row, reverse=True)
    opt = max(sum(min(q, t) for q in x) - K*t for t in [0]+x)
    verify(opt == sum(x[K:]), 'list tail')
    return opt


def audit():
    """Compare a common omission with one chosen separately for each law."""
    small = 0
    for m in range(1, 8):
        for row in combinations_with_replacement(range(6), m):
            for k in range(1, 9):
                list_error(row, k)
                small += 1
    forbidden = {0: ['1112', '1121', '1222', '2122'], 120: ['1221', '1222', '2122'],
                 141: ['1112', '1121', '1221']}
    loss = defaultdict(dict)
    example = {}
    tested = 0
    laws = {'0': construct(2820, 5358), 'A': construct(1880, 141), 'B': construct(3760, 141)}
    for name, P in laws.items():
        obs = rows(P)
        baseline = sum(list_error(row.values(), 4) for row in obs.values())
        for h, blocks in forbidden.items():
            b = {as_edges(t): v for t, v in obs[h].items()}
            fifth = sorted(b.values(), reverse=True)[4]
            for block in blocks:
                penalty = max(0, b[block] - fifth)
                e = f'{h}/{block}'
                loss[e][name] = baseline + penalty
                tested += 1
                if name == 'A' and e == '141/1112':
                    verify(b['1231'] == fifth, 'replacement')
                    example = dict(top=den-baseline, removed=b[block], replacement=fifth,
                                   error=baseline+penalty)
    worst = {e: max(z.values()) for e, z in loss.items()}
    verify(min(worst, key=worst.get) == '141/1112', 'minimiser')
    verify(min(worst.values()) == example['error'], 'example')
    verify(Fraction(example['error'], den) == Fraction(108088159, 730944000), 'bound')
    a = Fraction(1, 40)
    constant = Fraction(40**2, 90*47)*(1-a)
    base = Fraction(219977, 2256000)
    rule_one = base + constant*Fraction(4, 27)
    mixed = base + constant*Fraction(47, 87)/4
    verify(mixed < Fraction(59, 400) < Fraction(min(worst.values()), den) < rule_one, 'order')
    # Negative check. Let the witness depend on the law.
    weak = max(min(z[x] for z in loss.values()) for x in laws)
    verify(weak*400 < 59*den, 'quantifiers')
    return dict(omissions=loss, checked=tested, denominator=den, matrices=laws,
                example=example, changing_omission=weak, rule_one=str(rule_one),
                shared=str(mixed), synthetic_list_tests=small)


if __name__ == '__main__':
    print(json.dumps(audit(), sort_keys=True, indent=2))
