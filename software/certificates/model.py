"""Reconstruct the finite experiment. All interval endpoints are integers."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

H = 10**36
STATES = range(3)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


class Interval:
    """Closed interval [lo/H, hi/H]. Ambiguous comparisons stop the check."""

    def __init__(self, lo, hi=None):
        if hi is None:
            v = H * Fraction(lo)
            lo, hi = v // 1, -((-v) // 1)
        require(type(lo) is int and type(hi) is int and lo <= hi, 'invalid bounds')
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        b = interval(other)
        v = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Interval(min(v) // H, -(-max(v) // H))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        require(b.lo > 0, 'divisor must be positive')
        return self * Interval(H*H // b.hi, -(-H*H // b.lo))

    def __rtruediv__(self, other):
        return interval(other) / self

    def root(self):
        require(self.lo >= 0, 'negative radicand')
        return Interval(isqrt(self.lo * H), isqrt(self.hi * H) + 1)

    def floor(self):
        require(self.lo // H == self.hi // H, 'ambiguous floor')
        return self.lo // H


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def counts(path):
    n, w = [0]*9, [0]*3
    for i, j, k in zip(path, path[1:], path[2:]):
        n[3*i + j] += 1
        w[i] += int(i == k)
    return tuple(n), tuple(w)


def project(x, tilt, length):
    a, b = [Fraction(t, 64) for t in tilt]
    normal = 2 * (a*x[0] + b*x[1] + x[2]) / (1 + a*a + b*b)
    y, z, last = x[0] - normal*a, x[1] - normal*b, normal - x[2]
    require(last.lo >= length*H or last.hi < length*H, 'ambiguous bit')
    return (3*y - 4*z)/5, (4*y + 3*z)/5, int(last.lo >= length*H)


class Model:
    def __init__(self, spec):
        t = spec['length']
        step, origin = Fraction(spec['step']), Fraction(spec['origin'])
        roots = [Interval(i).root() for i in spec['mass_radicands']]
        p = [s/sum(roots) for s in roots]

        def unit(vector):
            norm = sum(p[i] * vector[i] * vector[i] for i in STATES).root()
            return [x/norm for x in vector]

        u = unit([-roots[1], 1, 0])
        v = unit([-roots[2], -roots[2], 1 + roots[1]])
        self.paths = Counter(counts(path) for path in product(STATES, repeat=t+2))
        self.base = sorted(self.paths)
        self.tables = sorted({n for n, w in self.base})
        self.gaps = len(self.tables) - 1
        self.scores = {}
        half_trace = {}
        for n in self.tables:
            def bilinear(a, b):
                return sum(n[3*i+j]*a[i]*b[j] for i, j in product(STATES, repeat=2))
            uu, uv = bilinear(u, u), bilinear(u, v)
            vu, vv = bilinear(v, u), bilinear(v, v)
            self.scores[n] = ((uu-vv)/roots[1], (uv+vu)/roots[1], (uv-vu)/roots[1])
            half_trace[n] = (uu+vv)/2
            check = half_trace[n] - (sum(n[4*i]/p[i] for i in STATES)-t)/2
            require(check.lo <= 0 <= check.hi, 'trace identity')

        self.labels, self.preferred = [], []
        for n, w in self.base:
            value = (sum(w[i]/p[i] for i in STATES) - t) / (t*roots[1])
            label = ((value-origin) / step).floor()
            centre = origin + (label + Fraction(1, 2))*step
            residue = (t*roots[1]*centre/spec['trace_scale']).floor() % 3
            diff = half_trace[n] - 2*residue
            preferred = diff.lo >= -2*H and diff.hi <= 2*H
            require(preferred or diff.lo > 2*H or diff.hi < -2*H, 'ambiguous preference')
            self.labels.append(label)
            self.preferred.append(preferred)

        tilts = [tuple(x) for x in spec['tilts_over_64']]
        self.ranks = [self.order(ab, t) for ab in tilts]
        self.pool = list(range(len(tilts)))
        for f, (a, b) in enumerate(tilts[:]):
            if f == 2:
                continue
            for delta in (1, 2):
                perturbed = (a + Fraction(delta, 2**36), b)
                require(self.order(perturbed, t) == self.ranks[f], 'changed perturbation')
                tilts.append(perturbed)
                self.pool.append(f)
        require(len(set(tilts)) == len(self.pool), 'duplicate tilt')
        self.rivals = [self.conflicts(rank) for rank in self.ranks]

    def order(self, tilt, length):
        projected = {n: project(self.scores[n], tilt, length) for n in self.tables}
        axes = []
        for k in (0, 1):
            order = sorted(self.tables, key=lambda n: projected[n][k].lo)
            for x, y in zip(order, order[1:]):
                require(projected[x][k].hi < projected[y][k].lo, 'unresolved score order')
            axes.append({n: i for i, n in enumerate(order)})
        return [(axes[0][n], axes[1][n], projected[n][2]) for n, w in self.base]

    def conflicts(self, rank):
        rivals = []
        for i, (n, w) in enumerate(self.base):
            a, b, bit = rank[i]
            row = []
            for j, (m, v) in enumerate(self.base):
                x, y, other = rank[j]
                if n == m or self.labels[i] != self.labels[j] or bit != other:
                    continue
                hard = w == v or (self.preferred[i] and self.preferred[j])
                rect = (min(a, x), max(a, x), min(b, y), max(b, y))
                row.append((j, hard, rect))
            rivals.append(row)
        return rivals
