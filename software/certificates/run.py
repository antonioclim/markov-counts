"""Read-only certificate replay. No external solver or network access."""
import json
from pathlib import Path
from .model import Model, require, Interval, H
from .linear import pair_problem, triple_problem, checked_records, certify, scaled
from .design import rounded, threshold, finite_design
from .boundary import check

ROOT = Path(__file__).resolve().parent


def unique(pairs):
    require(len(pairs) == len(dict(pairs)), 'duplicate JSON key')
    return dict(pairs)


def reject(token):
    raise ValueError('unsupported numeric token')


def parse(text):
    return json.loads(text, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)


def load(name):
    return parse((ROOT/'inputs'/name).read_text(encoding='utf-8'))


def experiment(spec):
    require(type(spec) is dict and set(spec) == {
        'length', 'mass_radicands', 'step', 'origin', 'trace_scale', 'tilts_over_64', 'ratios'
    }, 'experiment keys')
    require(type(spec['length']) is int and spec['length'] == 3, 'unsupported length')
    require(type(spec['trace_scale']) is int and spec['trace_scale'] == 22, 'trace scale')
    for key, values in [('mass_radicands', [1,2,3]), ('ratios', [1,2,4])]:
        require(spec[key] == values and all(type(x) is int for x in spec[key]), key)
    require(spec['step'] == '3/16' and spec['origin'] == '-7/128', 'side grid')
    frames = spec['tilts_over_64']
    require(type(frames) is list and len(frames) == 6 and
            all(type(ab) is list and len(ab) == 2 and
                all(type(x) is int and abs(x) <= 5 for x in ab) for ab in frames)
            and len({tuple(ab) for ab in frames}) == 6, 'invalid frames')
    return Model(spec)


def replay(model, records, s, ratios):
    build = pair_problem if s == 2 else triple_problem
    count, inequalities = 0, 0
    results = []
    cases = checked_records(records, s)
    for ratio in ratios:
        costs, plans = {}, {}
        for r, fs, cert in cases:
            if r != ratio:
                continue
            problem = build(model, fs, ratio)
            price, x, scale = certify(problem, cert)
            costs[fs] = price
            plans[fs] = rounded(model, fs, x, scale)
            count += 1
            inequalities += len(problem[1])
        pools = [list(range(6))]
        if s == 3:
            pools.append(model.pool)
        for pool in pools:
            base = threshold(costs, pool, s, False)
            strict = threshold(costs, pool, s, True)
            design = finite_design(model, base['classes'], plans)
            results.append({'ratio': ratio, 'pool': len(pool), 'finite_rule': base,
                            'repeat_exclusion_only': strict, 'finite_design': design})
    return {'certificates': count, 'inequalities': inequalities, 'experiments': results}


def compute():
    spec = load('instance.json')
    model = experiment(spec)
    return {'words': sum(model.paths.values()), 'table_return_pairs': len(model.base),
            'tables': len(model.tables), 'side_labels': len(set(model.labels)),
            'preferred': sum(model.preferred),
            'pairs': replay(model, load('pairs.json'), 2, spec['ratios']),
            'triples': replay(model, load('triples.json'), 3, spec['ratios']),
            'additional_witnesses': check(load('boundary.json'))}


def match(actual, expected):
    require(json.dumps(actual, sort_keys=True, allow_nan=False)
            == json.dumps(expected, sort_keys=True, allow_nan=False), 'reference mismatch')


def run():
    actual = compute()
    gold = parse((ROOT/'expected'/'report.json').read_text(encoding='utf-8'))
    match(actual, gold)
    return actual


def negative_tests():
    passed = []

    def invalid(name, fn, *args):
        try:
            fn(*args)
        except ValueError:
            passed.append('lp_'+name)
        else:
            raise ArithmeticError('accepted invalid input: '+name)

    for name, text in [('duplicate_key', '{"a":1,"a":2}'), ('float', '1.2'), ('nan', 'NaN')]:
        invalid(name, parse, text)
    for name, entries in [('index', [[1,'1'], [1,'2']]), ('bool', [[True,'1']]),
                          ('dimension', [[2,'1']]), ('negative_index', [[-1,'1']]),
                          ('unsorted', [[1,'1'], [0,'1']]), ('shape', [[1,'1',2]])]:
        invalid(name, scaled, entries, 2)
    for name, value in [('zero','0'), ('negative','-1'), ('reduction','2/4'),
                        ('syntax','01'), ('zero_denominator','1/0'), ('wrong_type',1)]:
        invalid(name, scaled, [[0,value]], 1)
    spec = load('instance.json')
    invalid('length', experiment, dict(spec, length=-1))
    invalid('grid', experiment, dict(spec, step='0'))
    invalid('tilts', experiment, dict(spec, tilts_over_64=[[1,3]]*6))
    invalid('ambiguous_floor', Interval(H-1, H).floor)
    model = experiment(spec)
    for s, filename, key, build in [(2,'pairs.json','1-0-0',pair_problem),
                                     (3,'triples.json','1-000',triple_problem)]:
        records = load(filename)
        cert = records.pop(key)
        invalid('missing_'+str(s), checked_records, records, s)
        problem = build(model, (0,)*s, 1)
        invalid('dual_index_'+str(s), certify, problem, [cert[0], [[len(problem[1]),'1']]])
        invalid('dual_value_'+str(s), certify, problem, [cert[0], [[0,'1000']]])
        cert[0][0][1] = '17/2'
        invalid('objective_'+str(s), certify, problem, cert)
    witnesses = load('boundary.json')
    witnesses[0][-1] = witnesses[0][-2]
    invalid('collinear', check, witnesses)
    invalid('wrong_type_reference', match, {'x': 1}, {'x': True})
    invalid('duality_gap', certify, (1, [({0: -1}, -1)]), [[[0, '2']], [[0, '1']]])
    return passed
