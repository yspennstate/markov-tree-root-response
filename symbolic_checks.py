"""Robust partitions with repeated labels and an intentionally tied grid point."""
import json,sys
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from random import Random
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_queries as prob
from topology_checks import geometry,binary

def recover(ids,y,eta):
    def groups(bag,c):
        L=list(bag);ans=[]
        while L:
            part=[L.pop()]
            for i in part:
                for j in L[:]:
                    if abs(y[min(i,j),max(i,j)]-c)>2*eta:
                        L.remove(j)
                        part.append(j)
            ans.append(part)
        return ans
    tree=set()
    def split(B):
        tree.add(sum(B))
        if len(B)<2:return
        centers={y[e] for e in combinations(sorted(B),2)}
        best=max([groups(B,c) for c in centers],key=len)
        assert len(best)>1
        for g in best:split(g)
    split(ids)
    return tree

def synthetic(rng):
    b=m=0
    def verify(T):
        ids,d=geometry(T)
        # Just two symbols for arbitrarily many nested levels.
        y={(i,j):7*((d[i,j]//8)%2)+rng.choice((-1,1)) for i,j in combinations(ids,2)}
        assert recover(ids,y,1)==T
    for n in range(3,8):
        for T in binary((1<<n)-1):
            verify(T);b+=1
    for n in range(4,20):
        for i in range(6):
            root,_,ch,_=prob.model(n,rng,False)
            verify({root}|{v for U in ch.values() for v in U})
            m+=1
    return dict(binary=b,mixed=m)

def simulate(rng):
    models=probes=steps=0
    for n in range(3,10):
        for rep in range(5):
            T=prob.model(n,rng,False)
            ids=[1<<i for i in range(n)]
            ask=lambda f:prob.response(T,f)
            p=ask({})
            a={i:ask({i:Q(1)})-p for i in ids}
            b={i:ask({i:Q(2)})-p for i in ids}
            mu={i:a[i]/(2*(b[i]-a[i]))-Q(1,2) for i in ids}
            m=min(abs(a[i]*(1+mu[i])) for i in ids)
            eps=m**3/10**10
            noise=lambda :rng.choice([-eps,eps])
            p0=p+noise()
            z=m*(Q(1,8)+Q(2*rng.randrange(59)+1,16*59))
            s={}
            for i in ids:
                low,high=Q(-1,2),Q(1,2)
                if a[i]<0:low,high=high,low
                for j in range(400):
                    steps+=1
                    u=(low+high)/2
                    val=ask({i:u})+noise()-p0
                    if abs(val-z)<=3*eps:break
                    if val<z:low=u
                    else:high=u
                else:raise AssertionError("not converged")
                assert abs(ask({i:u})-p-z)<=5*eps
                s[i]=u
            pair={}
            for i,j in combinations(ids,2):
                pair[i,j]=ask({i:s[i],j:s[j]})+noise()-p0
                def ideal(k):
                    return z/(a[k]*(1+mu[k])-mu[k]*z)
                exact=ask({i:ideal(i),j:ideal(j)})-p
                assert abs(pair[i,j]-exact)<=82*eps
                probes+=1
            assert recover(ids,pair,82*eps)==set(ids)|set(T[2])
            models+=1
    return dict(models=models,pair_queries=probes,bisection_readings=steps)

def planted():
    gamma=Q(1,4);m=gamma/4
    T=prob.special(gamma)
    def query(L,i):
        z=m*(Q(1,8)+Q(2*i+1,16*101))
        s=z/(m-z/2)
        return prob.response(L,{1:s,2:s})-Q(1,2)
    d=query(T,37)
    slope=Q(1,2)-(Q(1,4)-d*d)/32
    h=(4-8*slope)/(slope*slope-d*d)
    U=prob.special(gamma,h,d)
    hit=[i for i in range(101) if query(U,i)==query(T,i)]
    assert hit==[37]
    return dict(grid=101,collision_indices=hit)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Keep assertions enabled")
    rng=Random(6761203)
    print(json.dumps(dict(symbolic=synthetic(rng),scalar=simulate(rng),collision=planted()),indent=2))
