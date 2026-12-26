"""Exact finite slab counts for the cubic example in Section III."""
import json
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
from bisect import bisect_left
from itertools import product
ROOT=Path(__file__).resolve().parent

def need(ok,msg):
    if not ok:raise ValueError(msg)

def no_duplicates(pairs):
    need(len(pairs)==len(dict(pairs)),'repeated key')
    return dict(pairs)

def parse(raw):
    cfg=json.loads(raw,object_pairs_hook=no_duplicates)
    need(type(cfg) is dict and set(cfg)=={'T','u','cubic_root','interval_bits','powers_of_two'},'schema')
    need(all(type(cfg[k]) is int for k in cfg if k!='powers_of_two'),'integer inputs')
    ks=cfg['powers_of_two']
    need(type(ks) is list and all(type(k) is int for k in ks) and ks==list(range(19)),'grid')
    need((cfg['T'],cfg['u'],cfg['cubic_root'],cfg['interval_bits'])==(4096,1,2,80),'fixed design')
    return cfg

def root_floor(scale):
    lo,hi=scale,2*scale
    while lo+1<hi:
        m=(lo+hi)//2
        if m**3<2*scale**3:lo=m
        else:hi=m
    need(lo**3<2*scale**3<hi**3,'root isolation')
    return lo

def counts(L,J,ks,bits):
    """Exploit b1 > 2. At most one first coordinate can meet any threshold."""
    need(all(type(n) is int for n in (L,J,bits)) and 1<=L<=64 and 1<=J<=8 and 32<=bits<=128,'domain')
    need(type(ks) is list and ks and all(type(i) is int and 0<=i<bits for i in ks)
         and ks==sorted(set(ks)),'strict grid')
    scale=1<<bits
    a=root_floor(scale)
    # Twice b is (2+t+t^2, 2+2t+t^2, 2+2t+2t^2), t^3=2.
    unit=2*scale*scale
    b1=unit+a*scale+a*a
    b2=b1+a*scale
    b3=b2+a*a
    R=L*J
    need(b1>2*unit,'unique candidate')
    # Component errors after multiplying by unit are bounded by 11*scale each.
    err=33*R*scale
    need(2*(unit+err)<b1,'at most one integer in enlarged interval')
    levels=[unit>>k for k in reversed(ks)]
    delta=[[0]*len(ks) for _ in range(J)]
    for y in range(-R,R+1):
        for z in range(-R,R+1):
            value=b2*y+b3*z
            # Negate only after rounding, also for negative values.
            x=-((value+b1//2)//b1)
            r=max(abs(x),abs(y),abs(z))
            if r>R:continue
            val=abs(value+b1*x)
            i=bisect_left(levels,val+err)
            j=bisect_left(levels,val-err)
            if i!=j:
                # The exact boundary includes (2,0,-1) and its negative at k=0.
                # A nonzero conjugate pair has strictly positive product.
                need(i==j+1,'multiple uncertain thresholds')
                m=1<<ks[-1-j]
                A,B,C=2*m*(x+y+z),m*(x+2*y+2*z),m*(x+y+2*z)
                if min(cubic_norm(2-A,-B,-C),cubic_norm(2+A,B,C))>=0:
                    i=j
            if i<len(ks):
                delta[max(0,(r-1)//L)][i]+=1
    rows=[]
    for i in range(len(ks)):
        row=[];total=0
        for amounts in delta:
            total+=sum(amounts[:len(ks)-i])
            row.append(total)
        need(all(c>0 and c%2 for c in row),'slab symmetry')
        rows.append(row)
    return rows

def cubic_norm(a,b,c):
    return a**3+2*b**3+4*c**3-6*a*b*c

def direct_small(R,ks):
    # Independent cubic sign test. Real norm has the sign of its real factor.
    def nonnegative(a,b,c):
        return a**3+2*b**3+4*c**3-6*a*b*c>=0
    vals=[0]*len(ks)
    for x,y,z in product(range(-R,R+1),repeat=3):
        a,b,c=2*(x+y+z),x+2*y+2*z,x+y+2*z
        for j,k in enumerate(ks):
            m=1<<k
            vals[j]+=int(nonnegative(2-m*a,-m*b,-m*c) and nonnegative(2+m*a,m*b,m*c))
    return vals

def factor(row):
    return sum(F(n,s*s*row[0]) for s,n in enumerate(row,1))

def run():
    g=parse((ROOT/'inputs/grid.json').read_text('utf-8'))
    ks=g['powers_of_two']
    L=isqrt(g['T']);J=isqrt(L)
    grid=counts(L,J,ks,g['interval_bits'])
    for R in range(1,7):
        need([r[0] for r in counts(R,1,ks,48)]==direct_small(R,ks),'independent norm check')
    out=[]
    for k,row in zip(ks,grid):
        beta=1+F(k,12)
        exponent=4+min(F(1,4),max(0,F(9,4)-beta))
        out.append({'k':k,'beta':str(beta),'h':str(F(1,4096<<k)),
                    'A':row,'factor':str(factor(row)),'exponent':str(exponent)})
    return {'T':g['T'],'L':L,'J':J,'grid':out,'exact_factor':str(factor([1]*J))}

def negative_tests():
    raw=(ROOT/'inputs/grid.json').read_text('utf-8')
    ids=[]
    def reject(tag,f,*args):
        try:f(*args)
        except ValueError:ids.append(tag)
        else:raise RuntimeError('accepted '+tag)
    for k,v in [('T',4095),('T',True),('u',1.0),('powers_of_two',[0]*19),
                ('interval_bits',1),('extra',2),('cubic_root',3)]:
        reject('precision-'+k+'-'+str(v)[:4],parse,json.dumps({**json.loads(raw),k:v}))
    reject('precision-duplicate',parse,'{"T":4096,'+raw[1:])
    reject('precision-small',counts,0,2,[0],40)
    reject('precision-order',counts,4,2,[3,1],40)
    reject('precision-bits',counts,4,2,[0],20)
    return ids
