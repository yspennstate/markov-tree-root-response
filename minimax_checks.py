"""Finite checks for the two minimax lower bounds. No external libraries."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product,combinations
from math import comb
from decimal import Decimal,localcontext
import json


def matchings(points):
    if len(points)<2:
        yield ()
        return
    x,*rest = points
    yield from matchings(rest)
    for j,y in enumerate(rest):
        for other in matchings(rest[:j]+rest[j+1:]):
            yield ((x,y),)+other


def groups(n):
    # The noise hides a new point exactly when it is close to the star.
    # Use a small discrete parameter law to check the transcript grouping
    # by enumeration. A singleton inclusion bound is checked independently.
    m,delta = Q(1,64),Q(1,8)
    h = 16*delta
    eps = 50*delta*m**3
    lam = Q(1,8*n)
    alphas = tuple(k*m for k in (-4,-2,0,2,4))
    edges = list(combinations(range(n),2))
    catalog = list(matchings(list(range(n))))
    readings = {}
    def single(t):
        return m*t/(1+t/2)
    for i,(a,b) in enumerate(((Q(1),Q(2)),(-Q(1,2),Q(5)),(Q(4),-Q(5,6)))):
        x,y = single(a),single(b)
        d = (x+y)/(1+4*x*y)
        readings[i, None] = d
        for alpha in alphas:
            v = (x+y+h*alpha*x*y)/(1+(4+h)*x*y)
            assert abs(v-d)<=128*delta*m*m*abs(alpha-d)
            readings[i,alpha] = d if abs(v-d)<=eps else v
    def adapt(parameters):
        k = (n+2)%len(edges)
        step = 0
        result = []
        for j in range(len(edges)):
            e = edges[k]
            y = readings[step,parameters.get(e)]
            result.append((e,step,y))
            # Revisit discoveries before continuing. Later queries may
            # depend on continuous values as well as on visibility.
            if y == readings[step,None]:
                k = (k+1)%len(edges)
                step = (step+1)%3
            else:
                if step == 2:
                    k = (k+2)%len(edges)
                step = (step+1+int(y>readings[step,None]))%3
        return tuple(result)
    buckets = defaultdict(lambda:defaultdict(Q))
    norm = sum(lam**len(M) for M in catalog)
    for e in edges:
        assert sum(lam**len(M) for M in catalog if e in M)/norm <= lam
    cases = 0
    for M in catalog:
        for pars in product(alphas,repeat=len(M)):
            data = dict(zip(M,pars))
            history = adapt(data)
            V = tuple(e for e in M if any(k==e and y!=readings[i,None] for k,i,y in history))
            core = tuple((e,data[e]) for e in V)
            assert adapt(dict(core))==history
            extra = tuple(e for e in M if e not in V)
            buckets[core][extra] += (lam/len(alphas))**len(M)
            cases += 1
    assert sum(sum(z.values()) for z in buckets.values())==norm
    checks = 0
    for core,weights in buckets.items():
        live = dict(core)
        pts = set(range(n)).difference(*(set(e) for e in live))
        outcomes = adapt(live)
        mass = (lam/len(alphas))**len(live)
        assert weights[()]==mass and max(weights.values())==mass
        for H in matchings(sorted(pts)):
            wanted = mass
            for e in H:
                obs = [step for edge,step,y in outcomes if edge==e]
                assert all(readings[step,None]==y for k,step,y in outcomes if k==e)
                hidden = sum(all(readings[step,a]==readings[step,None] for step in obs)
                             for a in alphas)
                wanted *= lam*Q(hidden,len(alphas))
            assert weights.get(H,0)==wanted
            checks += 1
    return dict(matchings=len(catalog),assignments=cases,cores=len(buckets),weights_checked=checks)


def joint_error():
    # Direct conditional probabilities and marginalization, independent of
    # the line formula used in the upper estimate in the text.
    with localcontext() as ctx:
        ctx.prec = 85
        D = Decimal
        one = D(1)
        half = one/2
        cases = probes = 0
        smallest = one
        display = []
        for m in [one/16,one/64,one/1024]:
            tau = one/100000
            eps = tau*m**3
            for r in [1,2,4,16,128,1024,65536,10**6,10**7,10**8]:
                h = min(tau/32,one/r)
                def values(t):
                    c = one/(64+4*t).sqrt()
                    a = half-4*c
                    p = (a+half)/2
                    p0 = half-p*m/c
                    p1 = half+(1-p)*m/c
                    assert 0<a<half and 0<p0<p1<1
                    assert abs((1-p)*p0+p*p1-half)<D('1e-77')
                    def prob(u,v):
                        U = (1+p0*u)*(1+p0*v)
                        V = (1+p1*u)*(1+p1*v)
                        z0,z1 = (1-a)*U+a*V,(U+V)/2
                        return z1/(z0+z1)
                    return a,prob
                a,p = values(h)
                b,q = values(2*h)
                gap = ((1-a)**r-(1-b)**r)/2
                assert gap>=D(31)*r*h/5120
                smallest = min(smallest,gap/min(1,r*tau))
                for u,v in product([D('-.9999'),D('-.25'),D(1),D(2),D(20000)], repeat=2):
                    assert abs(p(u,v)-q(u,v))<=2*eps
                    probes += 1
                if m==one/16:
                    display.append([r,float(gap),float(gap/(r*h))])
                cases += 1
        return dict(cases=cases,probes=probes,smallest_ratio=float(smallest),curve=display)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(dict(matching={n:groups(n) for n in range(3,7)},joint=joint_error()),indent=2))
