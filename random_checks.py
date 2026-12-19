"""Finite checks of the independent real probe argument.

No finite computation tests the exceptional null set over continuous inputs.
We use exact probabilities on a large rational grid and exact partitions.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from random import Random
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_queries as basic

def partitions(n,least=1):
    if not n:
        yield ()
        return
    for a in range(least,n+1):
        for b in partitions(n-a,a):
            yield (a,)+b

def counts():
    total=tight=0
    for n in range(5,31):
        for sizes in partitions(n):
            if len(sizes)<2:continue
            total+=1
            expected=sum(Q(2*a*b,a+b) for a,b in combinations(sizes,2))
            expected+=sum(comb(a,2)+a-1-(a>=4) for a in sizes)
            assert expected<=comb(n,2)
            tight+=expected==comb(n,2)
    return dict(max_n=n,partitions=total,tight=tight)

def line(A,B):
    x,y=A;u,v=B
    w=(y-v)/(u-x)
    return w,y+x*w

def contains(t,z):
    return t[1]==z[1]-z[0]*t[0]

def read(n,ask,rng):
    p=ask({})
    top=(1/(p*(1-p)),(1-2*p)/(p*(1-p)))
    order=[1<<i for i in range(n)]
    rng.shuffle(order)
    points={};observed={};calls=0;triples=0
    def query(e,t):
        nonlocal calls
        i,j=e
        u=ask({i:Q(1)})-p;v=ask({j:t})-p
        d=ask({i:Q(1),j:t})-p
        calls+=1
        return d,(d-u-v)/(u*v)
    def first(e):
        if e not in points:
            points[e]=query(e,1+Q(rng.randrange(1,10**12),10**12))
        return points[e]
    blocks=[]
    while order:
        x=order[0]
        g=[x]
        for y in order[1:]:
            k=tuple(sorted((x,y)))
            if contains(first(k),top):observed[k]=top
            else:g.append(y)
        order=[u for u in order if u not in g]
        blocks.append(sorted(g))
    for i,A in enumerate(blocks):
        for B in blocks[i+1:]:
            for x in A:
                for y in B:observed[tuple(sorted((x,y)))]=top
    for block in blocks:
        edges=list(combinations(block,2))
        for e in edges:first(e)
        pool=set(edges)
        def classify(L):
            for e in sorted(pool):
                if contains(points[e],L):
                    observed[e]=L
                    pool.remove(e)
        old=calls
        # A repeated slope through one base point detects a collinear triple.
        for e in edges:
            if e not in pool:continue
            seen=set()
            for j in sorted(pool-{e}):
                z=line(points[e],points[j])
                if z in seen:
                    triples+=1
                    classify(z)
                    break
                seen.add(z)
        while pool:
            e=min(pool)
            classify(line(points[e],query(e,Q(3))))
        assert calls-old<=len(block)-1-int(len(block)>=4)
    assert len(observed)==comb(n,2)
    assert calls<=comb(n,2)+n-2
    return observed,calls,triples,blocks

def labels(n,law):
    """Read parameters by propagation down the actual tree for validation."""
    root,p,ch,edge=law
    expected={}
    def visit(h,m,c):
        w=m*(1-m)/(c*c);k=(1-2*m)/c
        if h in ch:
            for v in ch[h]:
                x,y=edge[v]
                visit(v,x+m*(y-x),c*(y-x))
            for i,j in combinations([1<<a for a in range(n) if h & (1<<a)],2):
                expected.setdefault((i,j),(w,k))
    visit(root,p,p*(1-p))
    return expected

def audit():
    rng=Random(172915346)
    runs=points=hits=0
    for n in range(5,12):
        for i in range(12):
            law=basic.model(n,rng,i%2==0)
            if i==0:
                # A recurrent line on different branches.
                law=(law[0],Q(1,2),law[2],{k:(Q(1,7),Q(6,7)) for k in law[3]})
            ref=labels(n,law)
            for trial in range(2):
                alg,c,t,b=read(n,lambda fields:basic.response(law,fields),rng)
                assert alg==ref
                assert sorted(sum(u) for u in b)==sorted(law[2][law[0]])
                runs+=1;points+=c;hits+=t
    return dict(trees=runs//2,runs=runs,counted_queries=points,collinear_groups=hits)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    print(json.dumps(dict(partitions=counts(),reconstruction=audit()),indent=2))
