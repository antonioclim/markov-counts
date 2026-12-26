"""Finite examples. Use the top-level verification command."""
from copy import deepcopy
from .design import HERE, compare, load, parse, require, validate
from .experiments import binning, grid, list_values, support, witness
from .slabs import exact_checks, exact_sums, finite_checks, weighted


def reference():
    return parse((HERE / 'expected' / 'anchors.json').read_text('utf8'))


def compute(c):
    values = list_values(c)
    values.update(witness=witness(c['words']), grid_labels=grid(c['grid']),
                  support=support(c['support']), bins=binning(c['bin_limits']),
                  exact_checks=exact_checks(), finite_checks=finite_checks(),
                  exact_sums=exact_sums(c['sums']['cutoffs']), weighted=weighted(c['sums']))
    return values


def run():
    values = compute(load())
    compare(values, reference())
    return values


def negative_tests():
    passed = []

    def rejects(name, function, data):
        try:
            function(data)
        except ValueError:
            passed.append('example_'+name)
        else:
            raise RuntimeError('invalid case accepted '+name)

    for name, text in [('duplicate', '{"a":{"x":1,"x":1}}'), ('boolean', '[true]'),
                       ('null', '[null]'), ('float', '[0.5]'), ('nan', '[NaN]'),
                       ('infinity', '[Infinity]'), ('large', '[1000000000001]')]:
        rejects(name, parse, text)
    original = load()
    for name, path, value in [
        ('word_state', ('words', 1), '1112124'),
        ('same_word', ('words', 0), original['words'][1]),
        ('vector_size', ('law', 'u'), [1, -1]),
        ('orthogonal', ('law', 'u'), [1, 0, -1]),
        ('nonpositive', ('law', 'scale'), [1, 6]),
        ('bad_eta', ('law', 'eta'), [3, 5]),
        ('zero_denominator', ('law', 'eta'), [1, 0]),
        ('unreduced', ('law', 'eta'), [2, 10]),
        ('extra_key', ('extra',), 0),
        ('list_zero', ('list_sizes', 0), 0),
        ('duplicate_size', ('list_sizes', 0), 2),
        ('boolean_size', ('list_sizes', 0), True),
        ('missing_length', ('lengths',), [1]),
        ('length_limit', ('lengths',), [1, 5, 8]),
        ('position_gap', ('support', 'positions'), [8, 10]),
        ('risk', ('support', 'epsilon'), [1, 1]),
        ('beta', ('support', 'beta'), [5, 2]),
        ('mass', ('grid', 'p', 0), [1, 2]),
        ('zero_step', ('grid', 'step'), [0, 1]),
        ('bin_limit', ('bin_limits', 0), 6),
        ('cutoff', ('sums', 'cutoffs'), [2, 3]),
        ('power', ('sums', 'powers'), [5]),
    ]:
        test = deepcopy(original)
        target = test
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
        rejects(name, validate, test)
    test = deepcopy(original)
    del test['sums']
    rejects('missing_field', validate, test)
    rejects('false_witness', witness, ['1121121', '1111121'])
    rejects('changed_final_state', witness, ['1121122', '1112121'])
    test = reference()
    for name, wrong in [('changed_success', '142/900'), ('numeric_success', 1)]:
        modified = deepcopy(test)
        modified['lists'][0]['equal_mixture'] = wrong
        rejects(name, lambda x: compare(test, x), modified)
    require(len(passed) == len(set(passed)), 'duplicate test name')
    return passed
