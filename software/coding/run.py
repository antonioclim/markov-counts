"""Finite zero-error code for uniform masses, three states and exact observation."""
import json
from itertools import product
from pathlib import Path
from collections import defaultdict, Counter

ROOT=Path(__file__).resolve().parent

def require(condition,reason):
    if not condition:
        raise ValueError(reason)

def unique(items):
    require(len(items)==len(dict(items)),'duplicate key')
    return dict(items)

def read_experiment(raw):
    x=json.loads(raw,object_pairs_hook=unique)
    require(type(x) is dict and set(x)=={'length','states','stationary_mass','side_step','words'},'fields')
    require(all(type(x[n]) is int for n in ('states','length','side_step')),'integer fields')
    require(x['length']==5 and x['side_step']==0 and x['states']==3,'fixed design')
    require(x['stationary_mass']==['1/3']*3,'uniform masses')
    require(type(x['words']) is list and len(x['words'])==2 and all(
        type(w) is str and len(w)==7 and set(w)<=set('123') for w in x['words']),'example words')
    require(x['words'][0]!=x['words'][1],'distinct examples')
    return x

def observe(word):
    """The final transition contributes to the side statistic only."""
    require(type(word) is str and 3<=len(word)<=8 and set(word)<=set('123'),'word domain')
    counts=[0]*9
    returns=[0]*3
    for i in range(len(word)-2):
        a,b,c=map(int,word[i:i+3])
        counts[3*(a-1)+b-1]+=1
        if a==c:
            returns[a-1]+=1
    return tuple(counts),tuple(returns)

def words(t):
    require(type(t) is int and 1<=t<=6,'supported lengths 1 to 6')
    return map(''.join,product('123',repeat=t+2))

def build(t):
    labels=defaultdict(set)
    for w in words(t):
        table,ret=observe(w)
        labels[table].add(sum(ret))
    decoder={}
    code={}
    for table in sorted(labels,key=lambda x:(-len(labels[x]),x)):
        message=1
        while any((y,message) in decoder for y in labels[table]):
            message+=1
        code[table]=message
        for y in labels[table]:
            decoder[y,message]=table
    return code,decoder

def encode(table,code):
    require(type(table) is tuple and len(table)==9 and all(type(n) is int and n>=0 for n in table)
            and table in code,'unrecognised table')
    return code[table]

def decode(y,m,decoder):
    require(type(y) is int and type(m) is int and (y,m) in decoder,'unused label and symbol')
    return decoder[y,m]

def verify(t,code,decoder):
    # Independent word-to-table reconstruction by counting edge strings.
    alphabet=set()
    used={}
    total=0
    for w in words(t):
        edges=Counter(w[i:i+2] for i in range(t))
        table=tuple(edges[i+j] for i in '123' for j in '123')
        y=sum(a==c for a,c in zip(w,w[2:]))
        m=encode(table,code)
        require(type(m) is int and m>0 and decode(y,m,decoder)==table,'decoding error')
        used[y,m]=table
        alphabet.add(m)
        total+=1
    require(used==decoder and set(code)==set(used.values()),'codebook extent')
    sizes=Counter(y for y,_ in used)
    require(alphabet==set(range(1,1+max(sizes.values()))),'gap to the fibre bound')
    return {'words':total,'tables':len(code),'fibre_sizes':[sizes[y] for y in range(t+1)],
            'alphabet':len(alphabet),'errors':0,'pairs':len(decoder)}

def run():
    x=read_experiment((ROOT/'inputs/experiment.json').read_text('utf-8'))
    code,decoder=build(x['length'])
    report=verify(x['length'],code,decoder)
    paths=[]
    for w in x['words']:
        n,r=observe(w)
        paths.append({'word':w,'counts':list(n),'returns':list(r),
                      'label':sum(r),'message':encode(n,code)})
    require(paths[0]['counts']==paths[1]['counts'] and paths[0]['label']!=paths[1]['label'],'witness')
    report['paths']=paths
    return report

def negative_tests():
    ids=[]
    def reject(name,func,*args):
        try:func(*args)
        except ValueError:ids.append(name)
        else:raise RuntimeError('invalid case passed '+name)
    raw=(ROOT/'inputs/experiment.json').read_text('utf-8')
    for k,v in [('states',3.0),('length',True),('side_step',False),('stationary_mass',['1/2']*3),
                ('words',['1231111']*2),('extra',4)]:
        reject('coding-'+k,read_experiment,json.dumps({**json.loads(raw),k:v}))
    reject('coding-duplicate',read_experiment,'{"states":3,'+raw[1:])
    for w in ('120','',4,'123333333'):
        reject('bad-word-'+str(w),observe,w)
    for t in (0,-1,7,True,5.0):
        reject('bad-length-'+str(t),build,t)
    code,d=build(5)
    reject('coding-unknown',encode,(0,)*9,code)
    reject('coding-invalid-label',decode,False,1,d)
    reject('coding-unknown-pair',decode,0,500,d)
    reject('coding-conflict',verify,5,dict.fromkeys(code,1),d)
    cut=d.copy()
    cut.pop(next(iter(cut)))
    reject('coding-missing',verify,5,code,cut)
    return ids

def codebook_rows():
    code,decoder=build(5)
    verify(5,code,decoder)
    return [[y,m,*n] for (y,m),n in sorted(decoder.items())]
