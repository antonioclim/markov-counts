"""Finite cube audit of the nominal pair score, using integer arithmetic only.

Unimodular box covers, no residue lookup. Exact comparisons in Q(sqrt2,sqrt3).
Only the Python standard library is needed. No network calls.
"""
from itertools import product, combinations
from math import isqrt, prod
from hashlib import sha256

def require(test, msg):
    if not test:
        raise ArithmeticError(msg)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def det(U):
    return dot(U[0],cross(U[1],U[2]))

def combine(U,w):
    return tuple(dot(c,w) for c in zip(*U))

# All ring elements represent a + b sqrt(2) + c sqrt(3) + d sqrt(6).
def scalar(k):
    return (k,0,0,0)

def add(*terms):
    return tuple(map(sum,zip(*terms)))

def scale(n,t):
    return tuple(n*v for v in t)

def sub(t,u):
    return tuple(a-b for a,b in zip(t,u))

def mul(t,u):
    a,b,c,d=t
    e,f,g,h=u
    return (a*e+2*b*f+3*c*g+6*d*h, a*f+b*e+3*(c*h+d*g),
            a*g+c*e+2*(b*h+d*f), a*h+d*e+b*g+c*f)

def sq(t):
    return mul(t,t)

def cube(t):
    return mul(t,sq(t))

def sign(n):
    return (n>0)-(n<0)

def sign_a(a,b):
    if a*b>=0:
        return sign(a+b)
    return sign(a)*sign(a*a-2*b*b)

def sgn(t):
    a,b,c,d=t
    p,q=sign_a(a,b),sign_a(c,d)
    if p*q>=0:
        return sign(p+q)
    return p*sign_a(a*a+2*b*b-3*c*c-6*d*d,2*a*b-6*c*d)

def positive(t):
    return t if sgn(t)>=0 else scale(-1,t)

a=(0,1,0,0)
b=(0,0,1,0)
Z=(1,1,1,0)
Zb=mul(Z,b)
normal=(scalar(6),scale(3,a),scale(2,b))

def form(v):
    x,y,z=v
    return (6*x,3*y,2*z,0)

def radius(v):
    return max(map(abs,v))

def passes(v):
    # r^2 |6x + 3 sqrt2 y + 2 sqrt3 z| < 12, retain one sign.
    return v>(0,0,0) and sgn(sub(scale(radius(v)**2,positive(form(v))),scalar(12)))<0

def cover(m,n):
    # Cover all vectors of infinity norm m..n obeying passes().
    S=10**22
    A=isqrt(2*S*S)
    B=isqrt(3*S*S)
    def image(v):
        x,y,z=v
        return (6*S*y,6*S*z,m**3*(6*S*x+3*A*y+2*B*z))
    limits=(6*S*n,6*S*n,12*m*S+5*n*m**3)
    # Only small boxes improve runtime. Coverage needs just |det U| = 1.
    U=[(1,0,0),(0,1,0),(0,0,1)]
    while True:
        U.sort(key=lambda t:dot(image(t),image(t)))
        for i,j in [(0,1),(0,2),(1,2)]:
            p,q=image(U[i]),image(U[j])
            k=(2*dot(p,q)+dot(p,p))//(2*dot(p,p))
            w=tuple(x-k*y for x,y in zip(U[j],U[i]))
            if dot(image(w),image(w))<dot(q,q):
                U[j]=w
                break
        else:
            break
    C=list(map(image,U))
    d=abs(det(C))
    require(abs(det(U))==1 and d==(6*S)**3*m**3,'basis')
    bounds=[]
    for j in range(3):
        co=cross(C[j-2],C[j-1])
        bounds.append(dot(tuple(map(abs,co)),limits)//d)
    return U,bounds

def grid(N):
    """Enumerate sign representatives in the filtered cube of radius N."""
    require(type(N) is int and 1 <= N <= 65536, 'unsupported cube radius')
    ans=set()
    examined=0
    m=1
    while m<=N:
        n=min(N,2*m-1)
        U,bounds=cover(m,n)
        examined+=prod(2*k+1 for k in bounds)
        for coeff in product(*(range(-k,k+1) for k in bounds)):
            v=combine(U,coeff)
            if m<=radius(v)<=n and passes(v):
                require(v not in ans,'duplicate')
                ans.add(v)
        m=n+1
    return sorted(ans),examined

def bilinear(M,v,w):
    return add(*(mul(mul(v[i],w[j]),M[i][j]) for i,j in product(range(3),repeat=2)))

def inner(x,y):
    return add(mul(Zb,mul(x[0],y[0])),mul(a,mul(x[1],y[1])))

def coordinates(v):
    e=form(v)
    h=[sub(scalar(66*x),mul(f,e)) for x,f in zip(v,normal)]
    M=[[scale(2,h[i]) if i==j else sub(h[3-i-j],add(h[i],h[j])) for j in range(3)] for i in range(3)]
    u=(scale(-1,a),scalar(1),scalar(0))
    w=(scale(-1,b),scale(-1,b),add(scalar(1),a))
    A,B=bilinear(M,u,u),bilinear(M,u,w)
    require(add(mul(Zb,A),mul(a,bilinear(M,w,w)))==scalar(0),'traceless')
    H=inner((A,B),(A,B))
    require(sgn(H)>0 and sgn(e)!=0,'non-degeneracy')
    return dot(v,v),sq(mul(Z,e)),(A,B),H

def ratio6(x,y):
    r,e,u,h=x
    s,f,w,k=y
    g=mul(h,k)
    dot2=sq(inner(u,w))
    det2=mul(mul(a,Zb),sq(sub(mul(u[0],w[1]),mul(w[0],u[1]))))
    require(add(dot2,det2)==g and sgn(det2)>=0,'angle')
    top=scale(36,cube(mul(det2,dot2)))
    bot=scale(max(r,s)**2,mul(sq(cube(g)),e if sgn(sub(e,f))>=0 else f))
    require(sgn(top)>=0 and sgn(bot)>0,'ratio signs')
    return top,bot

def larger(x,y):
    return sgn(sub(mul(x[0],y[1]),mul(x[1],y[0])))>0

def edge(x,unit):
    lo,hi=0,unit
    def exceeds(v):
        return sgn(sub(scale(unit**6,x[0]),scale(v**6,x[1])))>=0
    require(not exceeds(hi),'score >= 1')
    while lo+1<hi:
        mid=(lo+hi)//2
        if exceeds(mid):
            lo=mid
        else:
            hi=mid
    require(exceeds(lo) and not exceeds(hi),'bracket')
    return lo,hi

def direct(k):
    """Reference inventory for the small cubes only."""
    require(type(k) is int and 1 <= k <= 32, 'unsupported reference radius')
    return [v for v in product(range(-k, k+1), repeat=3) if passes(v)]


def inventory(vectors, n):
    require(vectors == sorted(set(vectors)), 'duplicate or unsorted vectors')
    require(all(radius(v) <= n and passes(v) for v in vectors), 'outside filtered cube')
    return sha256(''.join('%d,%d,%d\n' % v for v in vectors).encode('ascii')).hexdigest()


def scores(vectors):
    """Rank distinct pairs exactly, before finding decimal enclosures."""
    coords = {v: coordinates(v) for v in vectors}
    best = runner = (scalar(0), scalar(1))
    first = other = None
    over = count = 0
    for v, w in combinations(vectors, 2):
        t = ratio6(coords[v], coords[w])
        count += 1
        over += larger(t, (scalar(1), scalar(4**6)))
        if larger(t, best):
            runner, other = best, first
            best, first = t, [list(v), list(w)]
        elif larger(t, runner):
            runner, other = t, [list(v), list(w)]
    require(count == len(vectors)*(len(vectors)-1)//2, 'pair count')
    require(first and other and larger(best, runner), 'undecided first place')
    return {
        'pairs': count,
        'over_quarter': over,
        'first': first,
        'first_bounds': list(edge(best, 10**18)),
        'second': other,
        'second_bounds': list(edge(runner, 10**18))
    }


def calculate(spec):
    radii = spec['radii']
    vectors, total = grid(radii[-1])
    small_counts = []
    for k in radii[:-1]:
        subset = [v for v in vectors if radius(v) <= k]
        require(grid(k)[0] == direct(k) == subset, 'direct comparison')
        small_counts.append(len(subset))
    digest = inventory(vectors, radii[-1])
    # At radius one the bound Q > 1/4 need not be attained.
    # Enumerate even the discarded vectors before claiming a small-cube maximum.
    all_signs = [v for v in product(range(-1, 2), repeat=3) if v > (0, 0, 0)]
    single = scores(all_signs)
    large = scores(vectors)
    require(large['over_quarter'] >= 2, 'filter insufficient for second place')
    return {
        'radii': radii,
        'filtered_counts': small_counts + [len(vectors)],
        'largest_cube_coefficients': total,
        'largest_cube_digest': digest,
        'unit_cube_all_representatives': len(all_signs),
        'unit_cube_scores': single,
        'largest_cube_scores': large
    }
