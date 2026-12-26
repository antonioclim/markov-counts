"""Additional finite witnesses. Signs in Q(sqrt(2),sqrt(3)) are exact."""
from itertools import combinations
from math import gcd
from .model import require


def sign(x):
    return int(x > 0) - int(x < 0)


def pair(a, b):
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a-2*b*b)


def quartic(v):
    a, b, c, d = v
    x, y = pair(a,b), pair(c,d)
    if x*y >= 0:
        return sign(x+y)
    return x*pair(a*a+2*b*b-3*c*c-6*d*d, 2*a*b-6*c*d)


def multiply(a, b):
    result = [0]*4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i ^ j] += (1,2,3,6)[i & j]*x*y
    return result


def fits(v, t, m):
    x, y, z = v
    form = multiply((1,1,1,0), (6*x, 3*y, 2*z, 0))
    error = [m*m*t**3*r for r in multiply(form, form)]
    error[0] -= 36*10**30
    return m**4*sum(r*r for r in v)**2 <= t**3*10**60 and quartic(error) <= 0


def check(records):
    require(type(records) is list and len(records) == 3, 'witness count')
    result = []
    for i, record in zip((599,899,1199), records):
        require(type(record) is list and len(record) == 7, 'witness row')
        j, b, m, upper, t, x, y = record
        require(all(type(k) is int and k > 0 for k in (j,b,m,upper,t)), 'witness scalars')
        require(i == j and upper == m+1 and (t**3).bit_length()-1 in range(4*b, 4*b+4),
                'witness scale')
        for v in (x,y):
            require(type(v) is list and len(v) == 3 and all(type(k) is int for k in v)
                    and gcd(*v) == 1, 'primitive vector')
        require(any(x[a]*y[c] != y[a]*x[c] for a,c in combinations(range(3),2)), 'collinearity')
        require(all(fits(v,t,m) for v in (x,y)) and not all(fits(v,t,upper) for v in (x,y)),
                'witness threshold')
        result.append([j,b,m])
    return result
