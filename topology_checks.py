"""Check binary matching, adaptive insertion and indistinguishable queries.
Only the standard library is needed. See pair_queries.py for the direct response.
"""
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction as Q
from math import log2, ceil
from pathlib import Path
from random import Random
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_queries as prob

def leaf(mask):
    return mask & -mask
def split_tree(tree):
    children={x:[] for x in tree if x&(x-1)}
    parent={}
    for m in tree:
        a=[v for v in children if v!=m and m&v==m]
        if a:
            t=min(a,key=int.bit_count)
            parent[m]=t
            children[t].append(m)
    for v in children:
        assert sum(children[v])==v and len(children[v])>=2
        children[v].sort()
    return children,parent

@lru_cache(None)
def binary(labels):
    if not labels&(labels-1):return (frozenset([labels]),)
    result=[]
    k=labels&(labels-1)
    while k:
        if leaf(labels)&k:
            for a,b in product(binary(k),binary(labels^k)):
                result.append(a|b|{labels})
        k=(k-1)&labels
    return tuple(result)

def geometry(tree):
    children,parent=split_tree(tree)
    root=max(tree)
    height={root:4}
    pair={}
    def visit(m):
        if m not in children:return [m]
        pool=[]
        for x in children[m]:
            height[x]=height[m]+8
            group=visit(x)
            for i,j in product(pool,group):
                pair[i,j]=pair[j,i]=height[m]
            pool+=group
        return pool
    ids=visit(root)
    return sorted(ids),pair

def full_binary(tree):
    ids,H=geometry(tree)
    ws={}
    pair_count=0
    for i,j in combinations(ids,2):
        if i.bit_length()%2==1 and j==2*i:continue
        ws[i,j]=ws[j,i]=H[i,j]+(-1 if (i+5*j)%3 else 1)
        pair_count+=1
    n=len(ids)
    assert pair_count==n*(n-1)//2-n//2
    clusters={m for m in ids}
    for i,j in combinations(ids,2):
        group=i+j
        for k in ids:
            if k in (i,j):continue
            seen=[(ws[u,v],u|v) for u,v in combinations([i,j,k],2) if (u,v) in ws]
            assert len(seen)>=2
            (x,a),(y,b)=seen[:2]
            deep=(a^b) if abs(x-y)<4 else (a if x>y else b)
            if deep!=i+j:group|=k
        clusters.add(group)
    assert clusters==tree
    return pair_count

def centroid(G,S):
    # Compute sizes once for each rooted branch.
    root=next(iter(S))
    par={root:None}
    order=[root]
    for x in order:
        for y in G[x]&S:
            if y!=par[x]:
                assert y not in par
                par[y]=x
                order.append(y)
    assert len(par)==len(S)
    size={x:1 for x in order}
    for x in order[:0:-1]:size[par[x]]+=size[x]
    for x in order:
        sizes={y:(len(S)-size[x] if par[x]==y else size[y]) for y in G[x]&S}
        if max(sizes.values(),default=0)<=len(S)/2:return x,sizes
    raise AssertionError('missing centroid')

def insert(ids,probe):
    tree={ids[0]}
    labels={}
    pairs={}
    decisions=dict(upper=0,lower=0,node=0,edge=0)
    def value(i,j):
        if i>j:i,j=j,i
        if (i,j) not in pairs:pairs[i,j]=probe(i,j)
        return pairs[i,j]
    for z in ids[1:]:
        ch,pa=split_tree(tree)
        stem=max(tree)
        # Positive masks are internal nodes; -m is the edge just above m.
        G={s:set() for s in list(ch)+[-u for u in tree]}
        for u in tree:
            for x in [u,pa.get(u)]:
                if x in ch:
                    G[x].add(-u)
                    G[-u].add(x)
        def compare(v,branch):
            a=value(z,leaf(branch))-labels[v]
            return int(a>4)-int(a< -4)
        S=set(G)
        while len(S)>1:
            c,sizes=centroid(G,S)
            direction=None
            if c>0:
                for w in sorted(ch[c],key=lambda x:-sizes.get(-x,0)):
                    h=compare(c,w)
                    if h<0:
                        direction=-c;break
                    if h>0:
                        direction=-w;break
            else:
                v=-c
                if v!=stem and compare(pa[v],v)<=0:
                    direction=pa[v]
                elif v in ch and compare(v,ch[v][0])>=0:
                    direction=v
            if direction is None:
                S={c};break
            assert direction in sizes
            decisions['upper' if (direction==-c and c>0) or (c<0 and direction==pa.get(-c)) else 'lower']+=1
            keep={direction}
            active=[direction]
            while active:
                a=active.pop()
                for w in (G[a]&S)-keep-{c}:
                    keep.add(w)
                    active.append(w)
            assert 2*len(keep)<=len(S)
            S=keep
        c=S.pop()
        v=abs(c)
        decisions['node' if c>0 else 'edge']+=1
        moved={m for m in tree if m&v==v and (c>0 or m!=v)}
        tree=(tree-moved)|{z}|{m|z for m in moved}
        labels={m|z if m in moved else m:t for m,t in labels.items()}
        if c<0:
            tree.add(v|z)
            labels[v|z]=value(z,leaf(v))
    return tree,len(pairs),decisions

def audit():
    ctr=dict(binary=0,mixed=0,pairs=0,upper=0,lower=0,node=0,edge=0)
    max_factor=0
    rng=Random(19491)
    def verify(tree):
        nonlocal max_factor
        ids,W=geometry(tree)
        rng.shuffle(ids)
        def noisy(i,j):
            return W[i,j]+rng.choice([-1,1])
        new,cost,actions=insert(ids,noisy)
        assert new==tree
        delta=max(len(x) for x in split_tree(tree)[0].values())
        n=len(ids)
        max_factor=max(max_factor,cost/(n*delta*log2(n)/log2(delta)))
        for k,v in actions.items():ctr[k]+=v
        ctr['pairs']+=cost
    for n in range(3,8):
        count=0
        for tree in binary((1<<n)-1):
            full_binary(tree)
            count+=1
            if n<=6 or count%13==0:verify(tree)
        assert count==[3,15,105,945,10395][n-3]
        ctr['binary']+=count
    for n in (4,7,17,31,51,80):
        for sample in range(10):
            root,p,ch,channels=prob.model(n,rng,False)
            tree={u for C in ch.values() for u in C}|{root}
            verify(tree)
            ctr['mixed']+=1
        star={(1<<n)-1}|{1<<i for i in range(n)}
        comb={1<<i for i in range(n)}|{(1<<i)-1 for i in range(2,n+1)}
        for tree in (star,comb):verify(tree)
        ctr['mixed']+=2
    ctr['max_sample_ratio']=round(max_factor,5)
    return ctr

def nested(eta,choice,s,t,adjust=32):
    # Work conditionally through the three-leaf attachment, with one
    # outside branch if the local parent is not the observed root.
    root=7 if eta==1 else 15
    gamma=Q(1,4)
    fair=lambda x:((1-x)/2,(1+x)/2)
    channels={m:fair(gamma) for m in (1,2,4)}
    children={7:[1,2,4]}
    if root!=7:
        channels[7]=fair(eta)
        channels[8]=fair(Q(2,3))
        children[root]=[7,8]
    base=root,Q(1,2),children,channels
    if choice==0:return base
    d=prob.response(base,{1:s,choice:t})-Q(1,2)
    u=eta/2
    assert abs(d)<u
    slope=u-(u*u-d*d)/(adjust*u)
    inc=(4-4*slope/u)/(slope*slope-d*d)
    assert 0<inc<1/(u*u)
    c=1/(2/u+slope*inc)
    assert c*c*(4/(u*u)+4*inc+(d*inc)**2)==1
    p=(1-d*inc*c)/2
    m=1+choice
    channels[m]=(p-2*c/eta,p+2*c/eta)
    E=eta*gamma/(4*c)
    leaf=(Q(1,2)-p*E,Q(1,2)+(1-p)*E)
    channels[1]=channels[choice]=leaf
    assert all(0<a<b<1 for a,b in channels.values())
    children[7]=[m,6-choice];children[m]=[1,choice]
    return base

def ambiguities():
    total=checks=law=0
    sample=[Q(-91,100),Q(-1,3),Q(1,2),Q(1),Q(2),Q(41)]
    for eta in (Q(1),Q(1,2),Q(1,20)):
        star=nested(eta,0,0,0)
        for s,t in product(sample,repeat=2):
            xy=nested(eta,2,s,t)
            xz=nested(eta,4,t,s)
            xy2=nested(eta,2,s,t,64)
            assert xy[2]!=xz[2] and xy[2]==xy2[2]
            for f in [{1:s,2:t},{1:t,4:s},{2:t,4:t},{1:s},{2:t},{4:s},{}]+(
                    [{1:t,8:s},{2:t,8:s},{4:t,8:s}] if eta<1 else []):
                assert len({prob.response(T,f) for T in (star,xy,xz,xy2)})==1
                checks+=1
            assert prob.response(xy,{1:s,2:t+1})!=prob.response(xy2,{1:s,2:t+1})
            law+=1;total+=1
    return dict(topology_collisions=total,transcript_checks=checks,law_separations=law)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    print(json.dumps(dict(cases=audit(),ambiguities=ambiguities()),indent=2))
