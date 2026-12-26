"""Finite witness only. Exact rational intervals, no network or data extraction."""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import isqrt, floor

I = range(3)

def check(test,msg):
    if not test:
        raise ArithmeticError(msg)

@dataclass(frozen=True)
class Bounds:
    lo: Q
    hi: Q

    def __post_init__(self):
        check(isinstance(self.lo,Q) and isinstance(self.hi,Q) and self.lo<=self.hi,'invalid bounds')

    def __add__(self,other):
        t = box(other)
        return Bounds(self.lo+t.lo,self.hi+t.hi)
    __radd__=__add__

    def __neg__(self):
        return Bounds(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+(-box(other))

    def __mul__(self,other):
        t=box(other)
        values=[x*y for x in (self.lo,self.hi) for y in (t.lo,t.hi)]
        return Bounds(min(values),max(values))
    __rmul__=__mul__

    def __truediv__(self,other):
        t=box(other)
        check(t.lo>0,'nonpositive denominator')
        return self*Bounds(1/t.hi,1/t.lo)

    def root(self,bits):
        check(self.lo>=0,'negative radicand')
        check(type(bits) is int and 1<=bits<=512, 'root precision')
        n=2**bits
        i,j=(isqrt(floor(z*n*n)) for z in (self.lo,self.hi))
        return Bounds(Q(i,n),Q(j+1,n))

def box(x):
    if isinstance(x,Bounds):
        return x
    check(type(x) in (int,Q),'inexact input')
    return Bounds(Q(x),Q(x))

def index(x,b):
    check(type(b) is int and 0<=b<=256,'width')
    v=box(x)*(2**b)+Q(1,2)
    k=floor(v.lo)
    check(floor(v.hi)==k,'undecidable index')
    return k,min(v.lo-k,k+1-v.hi)

def band(x, radius, cap):
    check(type(radius) is int and radius>0, 'band radius')
    check(type(cap) is int and 0<=cap<=256, 'band cap')
    t=box(x)
    def single(a):
        check(abs(a)<=radius,'outside bands')
        return max(j for j in range(cap+1) if abs(a)*2**j<=radius)
    j=single(t.lo)
    check(j==single(t.hi) and (j==cap or t.lo*t.hi>0),'undecidable band')
    return j

def bit(x, pivot):
    check(type(pivot) is Q, 'threshold')
    t=box(x)
    if t.hi<pivot:
        return 0
    check(t.lo>=pivot,'undecidable bit')
    return 1


def measure(spec, bits):
    """Return the side cells, projected field cells and safe margin bounds."""
    T = spec['length']
    f, g = (Q(v, spec['tilt_denominator']) for v in spec['tilt_numerators'])
    b1, b2, bh = spec['widths']
    pivot = Q(1, 2**spec['threshold_exponent'])
    radius, cap = spec['radius'], spec['band_cap']
    sides, bands, flags = [], [], []
    a=box(2).root(bits)
    b=box(3).root(bits)
    Z=1+a+b
    u,v=(-a,1,0),(-b,-b,1+a)
    # Product of the two normalisers is (1+a) sqrt(ab/Z).
    c=(Z/(a*b)).root(bits)
    denom=1+f*f+g*g
    margins=[]
    records=[]
    for w in spec['returns']:
        side=((box(w[0])+box(w[1])/a+box(w[2])/b)*Z/T-1)/a
        h,m=index(side,bh)
        sides.append(h)
        margins.append(m)
    for N in spec['tables']:
        def form(r,s):
            return sum(N[i][j]*r[i]*s[j] for i,j in product(I,repeat=2))
        common=(1+a)*a*T
        X=(form(u,u)*Z/a-form(v,v)/b)/common
        Y=(form(u,v)+form(v,u))*c/common
        V=(form(u,v)-form(v,u))*c/common
        d=2*(V+X*f+Y*g)/denom
        x,y,z=X-d*f,Y-d*g,d-V
        bands.append([band(x,radius,cap),band(y,radius,cap)])
        flags.append(bit(z,pivot))
        check(z.hi<pivot,'non-strict bit witness')
        row=[]
        for point,width in ((x,b1),(y,b2),(y,b2+1)):
            key,margin=index(point,width)
            if key<0:
                check(int(point.lo*2**width+Q(1,2))==key+1,'truncation control')
            margins.append(margin)
            row.append(key)
        records.append(row)

    check(sides[0] == sides[1], 'different side cells')
    check(bands[0] == bands[1] and flags[0] == flags[1], 'inconsistent packet')
    check(records[0][:2] == records[1][:2], 'different base fields')
    check(records[0][2] != records[1][2], 'refinement failed')
    check(min(margins) > Q(0), 'border cell')
    return {
        'side': sides, 'bands': bands, 'bits': flags, 'fields': records,
        'margins_1e14': [floor(m * 10**14) for m in margins]
    }


def check_layers(N, w, layers):
    """Audit a completion independently of the augmenting-path network."""
    check(len(layers) == 3, 'slice count')
    for j, B in enumerate(layers):
        check(len(B) == 3 and all(len(row) == 3 for row in B), 'slice dimensions')
        check(all(type(x) is int and x>0 for row in B for x in row), 'slice positivity')
        check(list(map(sum, B)) == [N[i][j] for i in I], 'incoming')
        check(list(map(sum, zip(*B))) == list(N[j]), 'outgoing')
    check([sum(B[i][i] for B in layers) for i in I] == list(w), 'return totals')


def complete(N, w, T):
    """Construct the positive count slices and return the smallest residual slack."""
    # Allocate return counts. Use an augmenting-path network on each slice.
    check(sum(map(sum,N))==T and tuple(map(sum,N))==tuple(map(sum,zip(*N))),'table')
    diag=[]
    for i in I:
        weights=[Q(N[i][j]*N[j][i],sum(N[j])) for j in I]
        l,r=(floor(w[i]*weights[j]/sum(weights)) for j in (0,2))
        diag.append((l,w[i]-l-r,r))
    layers=[]
    slacks=[]
    for j in I:
        row=[N[i][j]-diag[i][j]-2 for i in I]
        col=[N[j][i]-diag[i][j]-2 for i in I]
        check(sum(row)==sum(col),'balance')
        slacks.extend(row+col+[sum(row)-row[i]-col[i] for i in I])
        check(min(slacks)>0,'infeasible margins')
        # Nodes 0..2 are rows, 3..5 are columns, 6 and 7 are terminals.
        cap=[[0]*8 for _ in range(8)]
        for i in I:
            cap[6][i]=row[i]
            cap[i+3][7]=col[i]
            for k in I:
                if i!=k:
                    cap[i][k+3]=T
        while sum(cap[6])>0:
            previous={6:None}
            queue=deque([6])
            while queue and 7 not in previous:
                s=queue.popleft()
                for t,value in enumerate(cap[s]):
                    if value>0 and t not in previous:
                        previous[t]=s
                        queue.append(t)
            check(7 in previous,'no augmenting path')
            edges=[]
            t=7
            while t!=6:
                edges.append((previous[t],t))
                t=previous[t]
            m=min(cap[s][t] for s,t in edges)
            for s,t in edges:
                cap[s][t]-=m
                cap[t][s]+=m
        B=[[diag[i][j] if i==k else 1+cap[k+3][i] for k in I] for i in I]

        layers.append(B)
    check_layers(N, w, layers)
    return layers, min(slacks)


def boundaries(spec):
    """Test exact ties and their two neighbours at distance 2**(-128)."""
    centre = Q(1, 2**spec['threshold_exponent'])
    radius, cap = spec['radius'], spec['band_cap']
    tiny=Q(1,2**128)
    count=0
    for b,k in product((0,1,75,76,77),(-2**80,-3,-2,-1,0,1,2,2**80)):
        pivot=(k+Q(1,2))/2**b
        check([index(pivot+t*tiny,b)[0] for t in (-1,0,1)]==[k,k+1,k+1],'rounding')
        count+=3
    for j in range(1,cap+1):
        for sign in (-1,1):
            check([band(sign*(Q(radius,2**j)+t*tiny),radius,cap) for t in (-1,0,1)]==[j,j,j-1],'band boundary')
            count+=3
    check([bit(centre+t*tiny,centre) for t in (-1,0,1)]==[0,1,1],'bit boundary')

    return count + 3


def calculate(spec):
    records = [measure(spec, k) for k in spec['root_precision']]
    check(records[0] == records[1], 'inconsistent interval evaluations')
    slack, layers = [], []
    for N, w in product(spec['tables'], spec['returns']):
        B, lower = complete(N, w, spec['length'])
        slack.append(lower)
        layers.append(B)
    return {
        'root_precision': spec['root_precision'],
        'measurements': records[0],
        'boundary_probes': boundaries(spec),
        'residual_slacks': slack,
        'positive_slices': layers
    }
