"""Finite probability calculations. Integer path weights and exact fractions."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, lcm, prod

from .design import rational, require

STATES = range(3)
SWAP = (1, 0, 2)


def table_returns(path):
    counts, returns = [0]*9, [0]*3
    for i, j, k in zip(path, path[1:], path[2:]):
        counts[3*i+j] += 1
        returns[i] += i == k
    return tuple(counts), tuple(returns)


def witness(words):
    samples = [table_returns(tuple(int(c)-1 for c in w)) for w in words]
    (a, v), (b, w) = samples
    require(a == b and v != w and words[0][-2:] == words[1][-2:], 'invalid witness')
    return dict(table=list(a), returns=[list(v), list(w)], T=sum(a), suffix=words[0][-2:])


def laws(c):
    eta, scale = map(rational, (c['eta'], c['scale']))
    joint = []
    for sign in (1, -1):
        p = [[F(1, 3) + sign*scale*u*v for v in c['v']] for u in c['u']]
        require(all(sum(row) == 1 and min(row) > 0 for row in p), 'stochasticity')
        require(all(sum(row) == 1 for row in zip(*p)), 'stationarity')
        require(all(sum(p[i][k]*p[k][j] for k in STATES) == F(1, 3)
                    for i, j in product(STATES, repeat=2)), 'two-step stationarity')
        joint.append([[eta*(i == j) + (1-eta)*p[i][j] for j in STATES] for i in STATES])
    d = lcm(*(x.denominator for q in joint for row in q for x in row))
    matrices = [[[int(d*x) for x in row] for row in q] for q in joint]
    require(all(matrices[0][i][j] == matrices[1][SWAP[i]][SWAP[j]]
                for i, j in product(STATES, repeat=2)), 'involution')
    return d, matrices


def swapped(n):
    return tuple(n[3*i+j] for i in SWAP for j in SWAP)


def enumerate_laws(t, d, matrices):
    # The last edge belongs to the likelihood, not to the transition table.
    by_label = defaultdict(dict)
    vectors, tables = defaultdict(set), defaultdict(set)
    for word in product(STATES, repeat=t+2):
        n, w = table_returns(word)
        vectors[n].add(w)
        tables[w].add(n)
        pair = by_label[sum(w)].setdefault(n, [0, 0])
        for z, q in enumerate(matrices):
            pair[z] += prod(q[i][j] for i, j in zip(word, word[1:]))
    denom = 3*d**(t+1)
    for z in (0, 1):
        require(sum(p[z] for group in by_label.values() for p in group.values()) == denom,
                'mass conservation')
    for y, row in by_label.items():
        for n, pair in row.items():
            require(row.get(swapped(n)) == pair[::-1], 'reflection of path masses')
            if t == 1:
                i, j = divmod(n.index(1), 3)
                for q, x in zip(matrices, pair):
                    require(x == q[i][j]*(q[j][i] if y else d-q[j][i]),
                            'direct three-symbol formula')
    return denom, by_label, vectors, tables


def performance(groups, denom, m, a, b):
    top = sum(sum(sorted((a*u+b*v for u, v in row.values()), reverse=True)[:m])
              for row in groups.values())
    return F(top, denom*(a+b))


def saddle(groups, denom, m):
    # Pick a Bayes list for the equal mixture. A single common fair coin
    # chooses this list or the list obtained by swapping states 1 and 2.
    success = [0, 0]
    for row in groups.values():
        selected = sorted(row, key=lambda n: (-sum(row[n]), n))[:m]
        for z in (0, 1):
            success[z] += sum(row[n][z] + row[swapped(n)][z] for n in selected)
    bound = performance(groups, denom, m, 1, 1)
    require(all(F(x, 2*denom) == bound for x in success), 'saddle payoffs')
    return bound


def list_values(c):
    d, matrices = laws(c['law'])
    rows, sweep = [], []
    for t in c['lengths']:
        denom, groups, vectors, tables = enumerate_laws(t, d, matrices)
        if t == 5:
            fibres = dict(pairs=sum(map(len, vectors.values())),
                          tables_with_multiple_vectors=sum(len(w)>1 for w in vectors.values()),
                          vectors_with_multiple_tables=sum(len(n)>1 for n in tables.values()))
        sizes = range(1, 10) if t == 1 else c['list_sizes']
        for m in sizes:
            known = performance(groups, denom, m, 1, 0)
            opt = saddle(groups, denom, m)
            other = performance(groups, denom, m, 3, 1)
            require(known == performance(groups, denom, m, 0, 1)
                    and opt <= other <= known <= 1, 'mixture order')
            if t == 1:
                grid = [performance(groups, denom, m, k, 100-k) for k in range(101)]
                require(min(grid) == opt and grid == list(reversed(grid)), 'mixture grid')
                sweep.append(dict(M=m, known=str(known), two_law=str(opt)))
            if m in c['list_sizes']:
                rows.append(dict(T=t, M=m, paths=3**(t+2), tables=len(vectors),
                                 vectors=len(tables), scalar_labels=len(groups),
                                 known=str(known), equal_mixture=str(opt),
                                 mixture_3_to_1=str(other)))
    return dict(lists=rows, fibres=fibres, one_step=sweep,
                paths=sum(3**(t+2) for t in c['lengths']), weight_denominator=d,
                scaled_kernels=matrices)


def label(x, h):
    # floor(x/(h sqrt(2))) including the negative branch.
    square = x*x/(2*h*h)
    n = isqrt(square.numerator//square.denominator)
    return n if x >= 0 else -n-int(n*n != square)


def grid(c):
    u, v, _ = map(rational, c['p'])
    h = rational(c['step'])
    values = (1/u-1, 1/v-1)
    gap = abs(1/u-1/v)
    require(h < gap and gap*gap < 2*h*h, 'test of slab width')
    return [[label(x-o, h) for x in values] for o in map(rational, c['origins_scaled'])]


def binning(limits):
    kmax, mmax = limits
    rows = []
    for k in range(1, kmax+1):
        previous = F(1)
        for m in range(1, mmax+1):
            weights = Counter()
            occupied = 0
            for assignment in product(range(k), repeat=m):
                weights[assignment.count(assignment[0])] += 1
                occupied += len(set(assignment))
            tie = sum(F(n, multiplicity) for multiplicity, n in weights.items())/k**m
            formula = F(k, m)*(1-(1-F(1, k))**m)
            require(tie == formula == F(occupied, m*k**m), 'bin probability')
            require(tie <= previous and 1-tie <= F(m-1, k), 'bin bound')
            rows.append(dict(K=k, m=m, success=str(tie)))
            previous = tie
    return rows


def support(c):
    eps, beta = rational(c['epsilon']), rational(c['beta'])
    before, at = c['positions']
    alpha = (F(5, 2)-beta)/3
    require(F(1, before) > eps == F(1, at), 'support boundary')
    require(max(alpha, 3*alpha-F(1, 8)) == alpha, 'pair exponent')
    joint = F(4)
    few, many = joint+3*alpha/2, joint+alpha
    return dict(joint=str(joint), separate_before=str(few), separate_at=str(many),
                saving_first=str(few-many), saving_second=str(many-joint),
                minimum_positions=ceil(1/eps))
