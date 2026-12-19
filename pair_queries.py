"""Finite tests for identification from two-site posterior responses.
Python 3.11 or later. Run with assertions enabled. No third-party packages.
"""
from fractions import Fraction as Q
from math import isqrt
from random import Random
from itertools import combinations, product
import json


def sqroot(x):
    u, v = isqrt(x.numerator), isqrt(x.denominator)
    assert u*u == x.numerator and v*v == x.denominator
    return Q(u,v)


def model(n,rng,attractive):
    """A vertex is the bit mask of its descendant leaves."""
    groups = [1<<i for i in range(n)]
    children = {}
    while len(groups) > 1:
        rng.shuffle(groups)
        count = rng.randint(2,min(4,len(groups)))
        block = groups[:count]
        groups = groups[count:]
        key = sum(block)
        children[key] = block
        groups.append(key)
    root = groups[0]
    channels = {}
    for block in children.values():
        for key in block:
            v = rng.sample(range(1,11),2)
            if attractive:
                v.sort()
            channels[key] = tuple(Q(z,11) for z in v)
    return root, Q(rng.randint(1,9),10), children, channels


def response(law,fields):
    """Direct likelihood calculation. This is the only access used by infer."""
    root,p,children,channels = law
    def evaluate(v):
        if v not in children:
            return Q(1),1+fields.get(v,Q(0))
        z = [Q(1),Q(1)]
        for w in children[v]:
            a,b = evaluate(w)
            for x,t in enumerate(channels[w]):
                z[x] *= a+t*(b-a)
        return z
    s,t = evaluate(root)
    return p*t/((1-p)*s+p*t)


def orient(law):
    """Flip each hidden state whose path to the root has negative sign."""
    root,p,children,channels = law
    out = {}
    def visit(x,rev):
        for y in children.get(x,()):
            u,v = channels[y]
            if rev:
                u,v = v,u
            flip = y in children and v < u
            out[y] = (1-u,1-v) if flip else (u,v)
            visit(y,flip)
    visit(root,False)
    return out


def infer(n,ask):
    leaves = [1<<i for i in range(n)]
    p = ask({})
    means = {}
    cov = {}
    a = {}
    b = {}
    for i in leaves:
        a[i] = ask({i:Q(1)})-p
        b[i] = ask({i:Q(2)})-p
        means[i] = (2*a[i]-b[i])/(2*(b[i]-a[i]))
        cov[i] = a[i]*(1+means[i])
    label = {}
    for i,j in combinations(leaves,2):
        u = ask({i:Q(1),j:Q(1)})-p
        v = ask({i:Q(1),j:Q(2)})-p
        assert abs(v-u) >= abs(cov[j])/12
        l = (u-a[i]-a[j])/(a[i]*a[j])
        r = (v-a[i]-b[j])/(a[i]*b[j])
        W = (l-r)/(v-u)
        K = l+u*W
        assert W > 0
        label[i,j] = label[j,i] = W,K
    children = {}
    kernels = {}
    def cluster(bag):
        if len(bag) == 1:
            return bag[0]
        x = sum(bag)
        W,K = min(label[i,j] for i,j in combinations(bag,2))
        cov[x] = 1/sqroot(K*K+4*W)
        means[x] = (1-K*cov[x])/2
        todo = list(bag)
        children[x] = []
        while todo:
            a = todo[0]
            matched = [y for y in todo if y==a or label[a,y][0]>W]
            todo = [y for y in todo if y not in matched]
            assert len(matched)<len(bag)
            for i,j in product(matched,todo):
                assert label[i,j]==(W,K)
            y = cluster(matched)
            beta = cov[y]/cov[x]
            u = means[y]-beta*means[x]
            kernels[y] = (u,u+beta)
            assert all(0<t<1 for t in kernels[y])
            children[x].append(y)
        return x
    root = cluster(leaves)
    assert means[root]==p and cov[root]==p*(1-p)
    return root,p,children,kernels


def check_random():
    rng = Random(130107)
    trials = dict(trees=0,queries=0,internal_vertices=0,edges=0,
                  reversed_channels=0,extra_comparisons=0)
    for n in range(2,11):
        for trial in range(12):
            law = model(n,rng,trial%3==0)
            queries = []
            def call(fields):
                assert len(fields)<=2
                queries.append(fields)
                return response(law,fields)
            result = infer(n,call)
            root,p,children,channels = law
            assert len(queries)==1+2*n+n*(n-1)
            assert result[:2] == (root,p)
            assert set(result[2])==set(children)
            assert result[3]==orient(law)
            for _ in range(3):
                z = {1<<i:Q(rng.randrange(-10,67),11) for i in range(n)}
                assert response(result,z)==response(law,z)
                trials['extra_comparisons'] += 1
            trials['trees'] += 1
            trials['internal_vertices'] += len(children)
            trials['edges'] += len(channels)
            trials['reversed_channels'] += sum(u>v for u,v in channels.values())
            trials['queries'] += len(queries)
    return trials


def special(gamma,deltaW=None,d=Q(0)):
    """Star or one hidden pair, with common symmetric terminal channels."""
    half = Q(1,2)
    root = 15
    plain = ((1-gamma)/2,(1+gamma)/2)
    if deltaW is None:
        return root,half,{root:[1,2,4,8]},{i:plain for i in [1,2,4,8]}
    W = 4+deltaW
    K = d*deltaW
    c = 1/sqroot(4*W+K*K)
    p = (1-K*c)/2
    low = half-p*gamma/(4*c)
    kernels = {3:(p-2*c,p+2*c),1:(low,low+gamma/(4*c)),
               2:(low,low+gamma/(4*c)),4:plain,8:plain}
    assert all(0<x<y<1 for x,y in kernels.values())
    return root,half,{root:[3,4,8],3:[1,2]},kernels


def checks():
    star = special(Q(1,4))
    half = Q(1,2)
    levels = [Q(-99,100),Q(-1,2),Q(1,9),Q(1),Q(2),Q(5),Q(90)]
    collisions = 0
    other = 0
    for s,t in product(levels,repeat=2):
        f = {1:s,2:t}
        d = response(star,f)-half
        # Choose a rational point on y^2 = 16+4x+d^2 x^2 near (0,4).
        slope = half-(half**2-d**2)/32
        x = (4-8*slope)/(slope**2-d**2)
        assert x>0
        sibling = special(Q(1,4),x,d)
        assert response(star,f)==response(sibling,f)
        collisions += 1
        assert response(star,{1:s,2:t+1})!=response(sibling,{1:s,2:t+1})
        for i,j in combinations((1,2,4,8),2):
            if (i,j)==(1,2):
                continue
            assert response(star,{i:s,j:t})==response(sibling,{i:s,j:t})
            other += 1
    data = []
    for delta in [Q(1,4),Q(1,8),Q(1,50)]:
        for k in (4,5,6,7,8,9,10):
            m = Q(1,2**k)
            star = special(4*m)
            sibling = special(4*m,4/(1-delta)**2-4)
            def gap(s,t):
                f = {1:s,2:t}
                return abs(response(star,f)-response(sibling,f))
            y = max(gap(s,t) for s,t in product(levels,repeat=2))
            assert 0<y<=304*delta*m**3
            data.append(dict(delta=str(delta),m=str(m),gap=str(y),
                             ratio=float(y/(delta*m**3))))
    return dict(exact_matches=collisions,unchanged_pairs=other,
                grid_pairs=len(levels)**2,noise=data)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(json.dumps(dict(trees=check_random(),controls=checks()),indent=2))
