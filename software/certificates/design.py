"""Finite rounded designs, with distinct tests for repeated tilts."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb
from .linear import parts
from .model import require


def rounded(model, fs, x, scale):
    s, d = len(fs), model.gaps
    cumulative = []
    for k in range(2*s):
        values = [0]
        for j in range(1, d+1):
            values.append(x[k*d+j] + (values[-1] if s == 2 else 0))
        cumulative.append(values)
    required = [set() for _ in cumulative]

    def options(k, rect):
        return [(cumulative[a][r]-cumulative[a][l], a, l, r) for a, l, r in parts(k, rect)]

    def assign(group, multiplier):
        value, axis, left, right = max(group)
        require(value*multiplier >= scale, 'rounding mass')
        required[axis].add((right-1, left))

    for i in range(len(model.base)):
        soft, costs, alternatives = [], [], []
        for k, f in enumerate(fs):
            others = []
            all_options = []
            for j, fixed, rect in model.rivals[f][i]:
                pair = options(k, rect)
                all_options.append(pair)
                if fixed:
                    assign(pair, 2)
                else:
                    others.append(pair)
            soft.append(others)
            alternatives.append(all_options)
            costs.append(min([scale] + [pair[0][0]+pair[1][0] for pair in all_options]))
        require(sum(costs) >= scale, 'independent rival bound')
        if s == 2:
            for a, b in product(*soft):
                assign(a+b, 4)
        else:
            for k, cost in enumerate(costs):
                if s*cost >= scale:
                    for pair in alternatives[k]:
                        assign(pair, 6)
    cuts = []
    for k, intervals in enumerate(required):
        hit = []
        for right, left in sorted(intervals):
            if not hit or hit[-1] < left:
                hit.append(right)
        require(len(hit)*scale <= 2*s*cumulative[k][-1], 'cut budget')
        cuts.append(hit)
    return cuts


def threshold(cost, pool, s, reject_repeated):
    # Repeated actual tilts differ from distinct tilts with identical ranks.
    n = len(pool)
    prices = {}
    for slots in product(range(n), repeat=s):
        key = tuple(sorted(pool[j] for j in slots))
        prices[slots] = None if reject_repeated and len(set(slots)) < s else cost[key]
    finite = Counter(x for x in prices.values() if x is not None)
    count = n**s
    infinity = count-sum(finite.values())
    for limit in sorted(finite):
        count -= finite[limit]
        if comb(s+1, s)*count < n**s:
            break
    else:
        return {'infinite': infinity, 'threshold': None}
    bad = {slots for slots, price in prices.items() if price is None or price > limit}
    require(len(bad) == count, 'strict tail')
    subsets = list(combinations(range(s+1), s))

    def potential(prefix):
        score = 0
        for indices in subsets:
            fixed = tuple(prefix[j] for j in indices if j < len(prefix))
            score += n**len(fixed)*sum(fixed+tail in bad for tail in
                                        product(range(n), repeat=s-len(fixed)))
        return score

    selected = ()
    for _ in range(s+1):
        values = [potential(selected+(i,)) for i in range(n)]
        require(sum(values) == n*potential(selected), 'conditional expectation')

        def tie(i):
            total = sum(prices[i, j] or 0 for j in range(n)) if s == 2 else 0
            return values[i], selected.count(i), total, i

        selected += (min(range(n), key=tie),)
    require(potential(selected) == 0, 'bad subset selected')
    if reject_repeated:
        require(len(set(selected)) == len(selected), 'repeated selection')
    return {'infinite': infinity, 'threshold': str(limit), 'strict_tail': count,
            'selected_ids': list(selected), 'classes': [pool[i] for i in selected]}


def decode(model, frames, cuts):
    # Check all bases in occupied packets, including multiple returns per table.
    ambiguous = [0]*len(model.base)
    missed = [0]*len(model.base)
    for k, f in enumerate(frames):
        groups = defaultdict(list)
        for i, (x, y, bit) in enumerate(model.ranks[f]):
            cells = tuple(sum(c < value for c in cuts[2*k+a]) for a, value in enumerate((x,y)))
            groups[model.labels[i], bit, cells].append(i)
        for group in groups.values():
            if len(group) < 2:
                continue
            if len({model.base[i][1] for i in group}) < len(group):
                return None
            preferred = {model.base[i][0] for i in group if model.preferred[i]}
            if len(preferred) > 1:
                return None
            tables = {model.base[i][0] for i in group}
            chosen = min(preferred or tables)
            for i in group:
                missed[i] += model.base[i][0] != chosen
                ambiguous[i] += len(tables) > 1
                if ambiguous[i] >= len(frames)-1:
                    return None

    def histogram(vector):
        return [sum(model.paths[x] for i, x in enumerate(model.base) if vector[i] == count)
                for count in range(len(frames)-1)]

    return {'ambiguous_words': histogram(ambiguous), 'missed_words': histogram(missed)}


def finite_design(model, frames, plans):
    cuts = [set() for _ in range(2*len(frames))]
    for subset in combinations(range(len(frames)), len(frames)-1):
        ordered = sorted(subset, key=frames.__getitem__)
        plan = plans[tuple(frames[i] for i in ordered)]
        for k, gaps in enumerate(plan):
            cuts[2*ordered[k//2]+k%2].update(gaps)
    for row in cuts:
        if not row:
            row.add(0)

    def charge():
        return max(2*(len(a)+1)*(len(b)+1) for a, b in zip(cuts[::2], cuts[1::2]))

    initial = charge()
    require(decode(model, frames, cuts), 'merged cuts')
    for row in cuts:
        for index in sorted(row):
            if len(row) == 1:
                break
            row.remove(index)
            if decode(model, frames, cuts) is None:
                row.add(index)
    return {'initial_charge': initial, 'final_charge': charge(),
            'cells': [len(row)+1 for row in cuts], **decode(model, frames, cuts)}
