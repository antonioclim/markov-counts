"""Read-only finite reproductions. All numerical comparisons are exact."""
import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
from . import cube, witness

ROOT = Path(__file__).resolve().parent


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _mapping(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, 'duplicate key')
        result[key] = value
    return result


def _reject(token):
    raise ValueError('non-integer number')


def parse(text):
    return json.loads(text, object_pairs_hook=_mapping, parse_constant=_reject,
                      parse_float=_reject)


def load(folder, name):
    return parse((ROOT / folder / (name + '.json')).read_text(encoding='utf-8'))


def vector(values, size, lower, upper):
    require(type(values) is list and len(values) == size, 'dimension')
    require(all(type(x) is int and lower <= x <= upper for x in values), 'integer range')


def check_cube(spec):
    require(type(spec) is dict and set(spec) == {'radii'}, 'cube keys')
    radii = spec['radii']
    vector(radii, 7, 1, 65536)
    require(radii[0] == 1 and radii[-1] == 65536 and radii[-2] <= 32
            and radii == sorted(set(radii)), 'radius schedule')


def check_witness(spec):
    keys = {'length', 'tables', 'returns', 'tilt_numerators', 'tilt_denominator',
            'widths', 'threshold_exponent', 'radius', 'band_cap', 'root_precision'}
    require(type(spec) is dict and set(spec) == keys, 'witness keys')
    T = spec['length']
    require(type(T) is int and 1 <= T <= 2**64, 'length')
    for key in ('tables', 'returns'):
        group = spec[key]
        require(type(group) is list and len(group) == 2 and group[0] != group[1],
                'two distinct instances')
    for matrix in spec['tables']:
        require(type(matrix) is list and len(matrix) == 3, 'table shape')
        for row in matrix:
            vector(row, 3, 1, T)
        totals = list(map(sum, matrix))
        require(sum(totals) == T and totals == list(map(sum, zip(*matrix))),
                'table balance')
    for row in spec['returns']:
        vector(row, 3, 1, T)
        require(sum(row) <= T, 'return total')
    vector(spec['tilt_numerators'], 2, -(2**32), 2**32)
    den = spec['tilt_denominator']
    require(type(den) is int and 1 <= den <= 2**32, 'tilt denominator')
    require(sum(x*x for x in spec['tilt_numerators']) < den*den, 'tilt norm')
    vector(spec['widths'], 3, 0, 255)
    vector(spec['root_precision'], 2, 1, 512)
    require(spec['root_precision'][0] < spec['root_precision'][1], 'precision schedule')
    vector([spec['threshold_exponent'], spec['radius'], spec['band_cap']], 3, 1, 96)


def match(actual, expected):
    # JSON comparison distinguishes booleans from integers even at nested leaves.
    require(json.dumps(actual, sort_keys=True, allow_nan=False)
            == json.dumps(expected, sort_keys=True, allow_nan=False), 'reference mismatch')


def run():
    output = {}
    for name, validate, compute in [('cube', check_cube, cube.calculate),
                                    ('witness', check_witness, witness.calculate)]:
        spec = load('inputs', name)
        validate(spec)
        calculated = compute(spec)
        match(calculated, load('expected', name))
        output[name] = calculated
    return output


def negative_tests():
    """Each control must fail for the specified reason. No input is modified."""
    passed = []

    def reject(label, reason, operation):
        try:
            operation()
        except (ValueError, ArithmeticError) as err:
            if str(err) != reason:
                raise
            passed.append('arith_' + label)
        else:
            raise ArithmeticError('accepted invalid case ' + label)

    reject('duplicate', 'duplicate key', lambda: parse('{"a":{"x":1,"x":2}}'))
    reject('nonfinite', 'non-integer number', lambda: parse('{"a":NaN}'))
    reject('decimal', 'non-integer number', lambda: parse('{"a":1.0}'))
    reject('extra_key', 'cube keys', lambda: check_cube({'radii': [], 'b': 1}))
    reject('radii_count', 'dimension', lambda: check_cube({'radii': [1]}))
    reject('radii_repeat', 'radius schedule',
           lambda: check_cube({'radii': [1, 2, 2, 7, 17, 32, 65536]}))
    for label, radius in [('bool', True), ('zero', 0), ('negative', -1),
                          ('fraction', Q(3, 2)), ('large', 65537)]:
        reject('radius_' + label, 'unsupported cube radius', lambda: cube.grid(radius))
    reject('direct_large', 'unsupported reference radius', lambda: cube.direct(33))
    # Five observations admitted by a first-coordinate-only test at unit radius.
    leaks = [(0, 1, -2), (0, 2, -2), (1, -2, 0), (1, -2, 1), (1, 0, -2)]
    valid = cube.grid(1)[0]
    require(len(valid) == 12 and len(set(valid + leaks)) == 17, 'unit fixture')
    for i, v in enumerate(leaks):
        require(abs(v[0]) <= 1 and cube.passes(v), 'first-coordinate-only filter')
        reject('unit_leak_' + str(i + 1), 'outside filtered cube',
               lambda: cube.inventory(sorted(valid + [v]), 1))
    reject('repeat_vector', 'duplicate or unsorted vectors',
           lambda: cube.inventory(valid + [valid[-1]], 1))
    spec = load('inputs', 'witness')
    check_witness(spec)

    def mutated(path, value):
        new = deepcopy(spec)
        obj = new
        for key in path[:-1]:
            obj = obj[key]
        obj[path[-1]] = value
        check_witness(new)

    T = spec['length']
    for label, reason, path, value in [
        ('length_bool', 'length', ('length',), True),
        ('truncated', 'table shape', ('tables', 0), []),
        ('row', 'dimension', ('tables', 0, 0), [1, 2]),
        ('entry', 'integer range', ('tables', 1, 0, 1), False),
        ('balance', 'table balance', ('tables', 0, 0, 1), 1),
        ('return_total', 'return total', ('returns', 0), [T, T, T]),
        ('duplicates', 'two distinct instances', ('returns', 1), spec['returns'][0]),
        ('denominator', 'tilt denominator', ('tilt_denominator',), 0),
        ('tilt', 'tilt norm', ('tilt_numerators',), [64, 0]),
        ('precision', 'precision schedule', ('root_precision',), [144, 144]),
        ('field', 'integer range', ('widths', 2), 256),
        ('threshold', 'integer range', ('threshold_exponent',), -1),
        ('cap', 'integer range', ('band_cap',), 0)
    ]:
        reject(label, reason, lambda: mutated(path, value))

    tiny, half, pivot = Q(1, 2**128), Q(1, 2), Q(1, 2**16)
    interval = witness.Bounds
    reject('index_split', 'undecidable index',
           lambda: witness.index(interval(-half-tiny, -half), 0))
    reject('bit_split', 'undecidable bit',
           lambda: witness.bit(interval(pivot-tiny, pivot), pivot))
    reject('band_split', 'undecidable band',
           lambda: witness.band(interval(Q(-3), Q(3)), 4, 8))
    reject('band_outside', 'outside bands', lambda: witness.band(4+tiny, 4, 8))
    reject('bits', 'width', lambda: witness.index(1, -1))
    reject('float', 'inexact input', lambda: witness.index(0.5, 76))
    reject('radical', 'negative radicand', lambda: witness.box(-1).root(144))
    reject('flow', 'infeasible margins',
           lambda: witness.complete(spec['tables'][0], [T, T, T], T))
    gold = load('expected', 'witness')
    broken = deepcopy(gold)
    broken['positive_slices'][0][0][0][0] += 1
    reject('slice', 'incoming', lambda: witness.check_layers(
        spec['tables'][0], spec['returns'][0], broken['positive_slices'][0]))
    reject('flow_reference', 'reference mismatch', lambda: match(gold, broken))
    wrong = deepcopy(gold)
    wrong['measurements']['bits'][0] = False
    reject('bool_reference', 'reference mismatch', lambda: match(gold, wrong))
    return passed
