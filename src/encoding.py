"""Test likelihood ratios, greedy colouring and recovery of integer records.

The path calculations enumerate all words up to the stated lengths. The
dictionary tests enumerate all assignments of non-empty subsets of three
labels to at most five vertices. The tests of precision include all integer
triples in each ambient simplex, even if a triple is unattainable.
"""

import json
from itertools import product
from fractions import Fraction as F
from math import prod


def require(test, label):
    if not test:
        raise ArithmeticError(label)


states = range(3)
cells = list(product(states, repeat=2))
p = [F(i, 90) for i in (40, 47, 3)]


def kernel_test(Q):
    """Test the entry floor, row sums and stationary distribution."""
    return min(Q.values()) >= F(1, 40) and all(
        sum(Q[i, j] for j in states) == 1 and
        sum(p[j]*Q[j, i] for j in states) == p[i] for i in states)


def block(i, j, k, l):
    """Return a signed two-by-two move with zero row and column sums."""
    return {(i, j): 1, (k, l): 1, (i, l): -1, (k, j): -1}


def ratios():
    """Check that the exponent in each ratio equals the edge multiplicity."""
    eta = F(1, 100000)
    counts = dict(prefixes=0, quotient_identities=0,
                  admissible_perturbations=0, broken_exponent_rejected=0)
    # The reference matrices are independence and a mixture with identity.
    for regular in (False, True):
        Q = {(i, j): (int(i == j)+7*p[j])/8 if regular else p[j] for i, j in cells}
        require(kernel_test(Q), 'reference')
        comparisons = {}
        for i, j in cells:
            k, r = (i+1)%3, (i+2)%3
            l, s = (j+1)%3, (j+2)%3
            U, V = block(i, j, k, l), block(i, j, r, s)
            require(set(U) & set(V) == {(i, j)}, 'overlap')
            Z = {e: U.get(e, 0)+V.get(e, 0) for e in cells}
            alts = []
            for move in (U, V, Z):
                q = {e: Q[e]+eta*move.get(e, 0)/p[e[0]] for e in cells}
                require(kernel_test(q), 'invalid alternative')
                require(not regular or max(abs(Q[e]-q[e]) for e in cells) < F(1, 1000), 'ball')
                counts['admissible_perturbations'] += 1
                alts.append(q)
            m = p[i]*Q[i, j]
            b = m*(m+2*eta)/(m+eta)**2
            require(0 < b < 1, 'base')
            comparisons[i, j] = alts, b
        for T in range(1, 7):
            for x in product(states, repeat=T+1):
                counts['prefixes'] += 1
                edges = list(zip(x, x[1:]))

                def prob(q):
                    return p[x[0]]*prod(q[e] for e in edges)

                ref = prob(Q)
                for e, (alt, b) in comparisons.items():
                    a, c, d = [prob(q)/ref for q in alt]
                    value = d/(a*c)
                    k = edges.count(e)
                    require(value == b**k, 'ratio identity')
                    require(value != b**(k+1), 'wrong exponent')
                    counts['broken_exponent_rejected'] += 1
                    counts['quotient_identities'] += 1
    return counts


def first_free(forbidden):
    """Return the least positive colour absent from the forbidden set."""
    j = 1
    while j in forbidden:
        j += 1
    return j


def palette():
    """Compare a dictionary of incidences with the full conflict graph."""
    instances = lookups = 0
    graphs = set()
    sets = [{j for j in range(3) if mask & (1 << j)} for mask in range(1, 8)]
    for P in range(1, 6):
        for labels in product(sets, repeat=P):
            instances += 1
            edges = tuple((i, j) for i in range(P) for j in range(i)
                          if labels[i] & labels[j])
            graphs.add((P, edges))
            index = {}
            greedy = []
            for i, S in enumerate(labels):
                # Full conflict graph in the reference calculation.
                greedy.append(first_free({greedy[j] for j in range(i) if labels[j] & S}))
                # Repeated labels must not create repeated incidences.
                record = sorted(set(list(S)*2))
                col = first_free({c for y in record for c, j in index.get(y, [])})
                require(greedy[i] == col, 'different colour')
                for y in record:
                    index.setdefault(y, []).append((col, i))
            for i, S in enumerate(labels):
                for y in S:
                    require([j for c, j in index[y] if c == greedy[i]] == [i], 'nonunique')
                    lookups += 1
    require(first_free({1}) != 1, 'lost constraint')
    require(instances == 19607 and len(graphs) == 647, 'graph counts')
    # The graphs field counts instances with multiplicity.
    return dict(graphs=instances, distinct_labeled_graphs=len(graphs),
                unique_decodings=lookups)


def digits_and_flows():
    """Recover each table from its digits and the flow at the endpoints."""
    total = 0
    for T in range(1, 8):
        b = 3*T+1
        for x in product(states, repeat=T+1):
            pairs = list(zip(x, x[1:]))
            N = {e: pairs.count(e) for e in cells}
            delta = [int(x[0] == i)-int(x[-1] == i) for i in states]
            vals = [x[:-1].count(i) for i in (1, 2)]+[N[i, j] for i in (1, 2) for j in (1, 2)]
            centre = [T//3]*2+[T//9]*4
            num = sum((a-c+b)*(2*b+1)**i for i, (a, c) in enumerate(zip(vals, centre)))
            rec = []
            for c in centre:
                num, digit = divmod(num, 2*b+1)
                rec.append(digit-b+c)
            require(num == 0, 'digits')
            r = [T-rec[0]-rec[1]]+rec[:2]
            # The row totals and endpoint differences determine the four
            # off-diagonal entries touching state zero, then its self-loop.
            M = dict(zip(product((1, 2), repeat=2), rec[2:]))
            for i in (1, 2):
                M[i, 0] = r[i]-sum(M[i, j] for j in (1, 2))
                M[0, i] = r[i]-delta[i]-sum(M[j, i] for j in (1, 2))
            M[0, 0] = r[0]-M[0, 1]-M[0, 2]
            require(M == N, 'flow')
            total += 1
    return total


def records():
    """Recover triples by both thresholds and a small scalar perturbation."""
    cnt = 0
    for T in range(1, 48):
        b = T+1
        rows = [[(v-k)//b for k in range(1, T+1)] for v in range(b)]
        for v in range(b):
            require(rows[v] == [0]*v+[-1]*(T-v) and abs(v) <= b, 'threshold')
        for i in range(b):
            for j in range(b-i):
                for k in range(b-i-j):
                    w = (i, j, k)
                    cnt += 1
                    h = 141*i+120*j+1880*k
                    obs = F(h*b**5+i+b*j+b*b*k, b**5)
                    require(0 <= obs-h < F(1, b*b), 'precision')
                    z = (obs-int(obs))*b**5
                    require(z.denominator == 1, 'digits')
                    require(tuple(int(z)//b**u%b for u in states) == w, 'perturbed label')
                    require(tuple(rows[t].count(0) for t in w) == w, 'growing q')
    require(141*40 == 120*47 and 40 != 48*47, 'tie')
    return cnt


if __name__ == '__main__':
    print(json.dumps(dict(ratios=ratios(), dictionary=palette(), mixed_radix=digits_and_flows(),
                          thresholds_and_perturbed_row=records()), indent=2, sort_keys=True))
