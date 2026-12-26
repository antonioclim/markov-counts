"""Read the finite experimental design and independent comparison values."""
import json
from fractions import Fraction
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def _mapping(pairs):
    require(len(pairs) == len(dict(pairs)), 'duplicate JSON key')
    return dict(pairs)


def _no_real(x):
    raise ValueError('only integer JSON numerals are permitted')


def _check_types(value):
    if type(value) is int:
        require(abs(value) <= 10**12, 'integer outside domain')
    elif type(value) is str:
        require(value.isascii(), 'non-ASCII field')
    elif type(value) in (dict, list):
        for x in value.values() if type(value) is dict else value:
            _check_types(x)
    else:
        raise ValueError('boolean or null field')


def parse(text):
    data = json.loads(text, object_pairs_hook=_mapping, parse_constant=_no_real,
                      parse_float=_no_real)
    _check_types(data)
    return data


def keys(x, fields):
    require(type(x) is dict and set(x) == set(fields.split()), 'key set')


def vector(x, n, low, high):
    require(type(x) is list and len(x) == n and
            all(type(v) is int and low <= v <= high for v in x), 'integer vector')


def rational(x):
    vector(x, 2, 1, 1000)
    require(gcd(*x) == 1, 'noncanonical fraction')
    return Fraction(*x)


def sequence(x, low, high):
    require(type(x) is list and 0 < len(x) <= high - low + 1, 'list size')
    vector(x, len(x), low, high)
    require(x == sorted(set(x)), 'unordered or duplicate item')


def validate(c):
    keys(c, 'words law lengths list_sizes grid bin_limits sums support')
    w = c['words']
    require(type(w) is list and len(w) == 2 and
            all(type(z) is str and len(z) == 7 and set(z) <= set('123') for z in w)
            and w[0] != w[1], 'word pair')
    p = c['law']
    keys(p, 'u v scale eta')
    for axis in ('u', 'v'):
        vector(p[axis], 3, -8, 8)
        require(sum(p[axis]) == 0 and any(p[axis]), 'contrast')
    require(sum(a*b for a, b in zip(p['u'], p['v'])) == 0, 'orthogonality')
    require(rational(p['eta']) <= Fraction(1, 2), 'holding probability')
    require(all(abs(a*b)*rational(p['scale']) < Fraction(1, 3)
                for a in p['u'] for b in p['v']), 'strict positivity')
    sequence(c['lengths'], 1, 7)
    require({1, 5} <= set(c['lengths']), 'missing length')
    sequence(c['list_sizes'], 1, 9)
    vector(c['bin_limits'], 2, 1, 6)
    require(c['bin_limits'][0] <= 5, 'bin count')
    g = c['grid']
    keys(g, 'p step origins_scaled')
    for key, n in [('p', 3), ('origins_scaled', 2)]:
        require(type(g[key]) is list and len(g[key]) == n, 'grid dimension')
    require(sum(map(rational, g['p'])) == 1 and rational(g['step']) <= 1, 'grid data')
    require(len(set(map(rational, g['origins_scaled']))) == 2, 'distinct origins')
    s = c['sums']
    keys(s, 'cutoffs finite_cutoffs powers')
    sequence(s['cutoffs'], 1, 512)
    sequence(s['finite_cutoffs'], 2, 32)
    sequence(s['powers'], 0, 4)
    require(all(x & (x-1) == 0 for x in s['cutoffs'] + s['finite_cutoffs']),
            'dyadic cut-offs')
    a = c['support']
    keys(a, 'positions epsilon beta')
    vector(a['positions'], 2, 1, 1000)
    require(a['positions'][0]+1 == a['positions'][1], 'adjacent support sizes')
    require(rational(a['epsilon']) < 1 and
            Fraction(37, 16) <= rational(a['beta']) < Fraction(5, 2),
            'list threshold regime')
    return c


def load():
    return validate(parse((HERE / 'inputs' / 'design.json').read_text('utf8')))


def compare(values, anchors):
    require(type(anchors) is dict, 'expected object')
    reserved = ('lists', 'weighted', 'witness', 'fibres', 'grid_labels', 'support')
    require(set(anchors) == set(reserved), 'expected fields')
    for k in reserved:
        # Serialisation distinguishes e.g. 1, 1.0, true and "1".
        require(json.dumps(values[k], sort_keys=True) == json.dumps(anchors[k], sort_keys=True),
                'mismatch in '+k)
