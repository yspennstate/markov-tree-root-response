"""Scalar noise tests on explicit three-leaf laws, using rational arithmetic.
The reported numerical transition estimates use an 80-decimal-place sqrt.
"""
from pathlib import Path
import json,sys
from fractions import Fraction as Q
from math import isqrt
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parent))
from pair_queries import response

def fair(v):
    return (1-v)/2,(1+v)/2

def three(m,r,leaf=2,sign=1):
    g=4*m;pair=leaf+1
    e={pair:fair(r),1:fair(g/r),leaf:fair(sign*g/r),6-leaf:fair(g)}
    assert all(0<a<1 and 0<b<1 and a!=b for a,b in e.values())
    return 7,Q(1,2),{7:[pair,6-leaf],pair:[1,leaf]},e

def gap(A,B):
    grid=[Q(-999,1000),Q(-1,2),Q(1,2),Q(1),Q(2),Q(19),Q(10000)]
    samples=0;z=0
    for i,j in ((1,2),(1,4),(2,4)):
        for s,t in product(grid,repeat=2):
            q={i:s,j:t}
            z=max(z,abs(response(A,q)-response(B,q)))
            samples+=1
    return z,samples

def noisy(m,r,sign,delta):
    law=three(m,r,sign=sign);W=4/r**2
    eps=delta*m**3/24000
    arr=[response(law,q) for q in ({},{1:1},{1:2},{2:1},{2:2},{1:1,2:1},{1:1,2:2})]
    worst=trans=0
    count=0
    for signs in product((-1,1),repeat=7):
        p,x,y,t,u,d,f=[v+s*eps for s,v in zip(signs,arr)]
        a=x-p;b=t-p;B=u-p
        d-=p;f-=p
        l=(d-a-b)/(a*b);h=(f-a-B)/(a*B)
        w=(l-h)/(f-d)
        k=l+w*d
        worst=max(worst,abs(w-W)*m**3/eps)
        assert abs(w-W)<=delta
        assert abs(k)*m**2<=121000*eps
        for z,v,s in ((x,y,1),(t,u,sign)):
            pi=(z-p)/(2*(v-z))-Q(1,2)
            assert abs(pi-Q(1,2))<=48*eps/m
            assert abs((z-p)*(1+pi)-m*s)<=52*eps
        radicand=k*k+4*w
        den=10**80
        A=Q(isqrt((radicand*den**2).__floor__()),den)
        assert A*A<=radicand<(A+Q(1,den))**2
        est=(1-k/A)/2
        for v in (0,1):
            out=est+(v-p)/(A*p*(1-p))
            trans=max(trans,abs(out-fair(r)[v])*m**3/eps)
        count+=1
    assert trans<=83000
    return count,worst,trans

def run():
    output=[];traces=exact=0
    largest=tables=0
    for k in (4,6,9,12):
        m=Q(1,2**k)
        for delta in (Q(1,4),Q(1,11),Q(1,100)):
            r=1-delta
            t,n=gap(three(m,r,2),three(m,r,4))
            assert 0<t<=304*delta*m**3
            traces+=n
            alpha=delta/(24000*1024)
            x,n=gap(three(m,Q(1,2)),three(m,Q(1,2)+alpha))
            assert 0<x<=1821*alpha*m**3
            traces+=n
            for sign in (-1,1):
                a,b,c=noisy(m,r,sign,delta)
                exact+=a;largest=max(largest,b);tables=max(tables,c)
            output.append(dict(m=str(m),delta=str(delta),topology_ratio=float(t/(delta*m**3)),
                               transition_ratio=float(x/(alpha*m**3))))
    return dict(two_site_comparisons=traces,corner_tests=exact,max_slope_ratio=float(largest),
                max_transition_ratio=float(tables),grid=output)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    print(json.dumps(run(),indent=2))
