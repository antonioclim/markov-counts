"""Rebuild sparse inequalities and verify both sides over exact rationals."""
from fractions import Fraction
from itertools import product, combinations_with_replacement
from math import lcm
import re
from .model import require


def parts(k, rect):
    return ((2*k, *rect[:2]), (2*k+1, *rect[2:]))


def pair_problem(model, fs, ratio):
    # Direct gap masses, with two auxiliary variables per nontrivial base.
    d = model.gaps
    rows = []
    for axis in range(4):
        row = {1+axis*d+g: 1 for g in range(d)}
        row[0] = -1 if axis % 2 else -ratio
        rows.append((row, -1))
    size = 1 + 4*d
    hard = set()
    for i in range(len(model.base)):
        soft = [[], []]
        for k, f in enumerate(fs):
            for j, fixed, rect in model.rivals[f][i]:
                if fixed and i > j:
                    continue
                indices = tuple(1+axis*d+g for axis, a, b in parts(k, rect) for g in range(a, b))
                if fixed:
                    hard.add(indices)
                else:
                    soft[k].append(indices)
        if all(soft):
            rows.append(({size: -1, size+1: -1}, -1))
            for k, alternatives in enumerate(soft):
                for indices in alternatives:
                    row = dict.fromkeys(indices, -1)
                    row[size+k] = 1
                    rows.append((row, 0))
                rows.append(({size+k: 1}, 1))
            size += 2
    rows.extend((dict.fromkeys(indices, -1), -1) for indices in sorted(hard))
    return size, rows


def triple_problem(model, fs, ratio):
    # Cumulative masses. Include every independent combination of soft rivals.
    d = model.gaps
    rows = []
    for k in range(6):
        rows.append(({0: -1 if k % 2 else -ratio, (k+1)*d: 1}, -1))
        for i in range(d):
            row = {k*d+i+1: -1}
            if i:
                row[k*d+i] = 1
            rows.append((row, 0))

    def add(segments):
        row = {}
        for k, a, b in segments:
            if a < b:
                if a:
                    row[k*d+a] = 1
                row[k*d+b] = -1
        require(row, 'empty conflict')
        rows.append((row, -1))

    for k, f in enumerate(fs):
        fixed = {r for group in model.rivals[f] for j, hard, r in group if hard}
        for rect in sorted(fixed):
            add(parts(k, rect))
    for i in range(len(model.base)):
        choices = [sorted({r for j, hard, r in model.rivals[f][i] if not hard}) for f in fs]
        for triple in product(*choices):
            add(seg for k, r in enumerate(triple) for seg in parts(k, r))
    return 1+6*d, rows


def scaled(entries, size):
    require(type(entries) is list and 0 < len(entries) <= size, 'sparse dimension')
    coefficients = {}
    last = -1
    for term in entries:
        require(type(term) is list and len(term) == 2, 'sparse entry')
        i, s = term
        require(type(i) is int and last < i < size, 'invalid or repeated index')
        last = i
        require(type(s) is str and re.fullmatch(r'[1-9][0-9]{0,15}(/[1-9][0-9]{0,15})?', s),
                'positive rational required')
        value = Fraction(s)
        require(str(value) == s, 'unreduced fraction')
        coefficients[i] = value
    scale = lcm(*(x.denominator for x in coefficients.values()))
    vector = [0]*size
    for i, x in coefficients.items():
        vector[i] = x.numerator*(scale // x.denominator)
    return vector, scale


def certify(problem, cert):
    size, rows = problem
    require(type(cert) is list and len(cert) == 2, 'primal and dual required')
    x, px = scaled(cert[0], size)
    y, py = scaled(cert[1], len(rows))
    reduced = [py] + [0]*(size-1)
    lower = 0
    for j, (row, rhs) in enumerate(rows):
        require(sum(x[k]*a for k, a in row.items()) <= px*rhs, 'primal infeasible')
        if y[j]:
            lower -= rhs*y[j]
            for k, a in row.items():
                reduced[k] += a*y[j]
    require(min(reduced) >= 0, 'dual infeasible')
    require(x[0]*py == lower*px, 'duality gap')
    return Fraction(x[0], px), x, px


def family_keys(s):
    require(type(s) is int and s in (2, 3), 'unsupported tuple size')
    separator = '-' if s == 2 else ''
    return {str(r)+'-'+separator.join(map(str, fs)): (r, fs)
            for r in (1, 2, 4) for fs in combinations_with_replacement(range(6), s)}


def checked_records(records, s):
    keys = family_keys(s)
    require(type(records) is dict and records.keys() == keys.keys(), 'certificate key set')
    return [(r, fs, records[k]) for k, (r, fs) in keys.items()]
