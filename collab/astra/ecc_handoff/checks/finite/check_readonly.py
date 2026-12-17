"""Only affine incidences, tiny entropy tables, and rational inequalities."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, log2, perm
from random import Random

def incidence(r,h,forms):
    H=[a for a in range(1,r) if pow(a,h,r)==1]
    assert len(H)==h
    def orbit(f):
        return min(tuple(a*v%r for v in f) for a in H)
    O=[orbit(f) for f in forms]
    N=Counter(O)
    m=len(forms)
    zero=multi=single=0
    n=[0]*m
    keys=set()
    for x in range(1,r):
        v=[(a+b*x)%r for a,b in forms]
        if any(w==0 and O[i]!=(0,0) for i,w in enumerate(v)):
            zero+=1
            continue
        P=[(i,j,a) for j in range(m) if v[j]
           for i in range(j) if v[i] and O[i]!=O[j]
           for a in H if v[j]==a*v[i]%r]
        if len(P)==1:
            i,j,a=P[0]
            assert (i,j,a) not in keys and N[O[i]]==N[O[j]]==1
            keys.add((i,j,a))
            n[j]+=1
            single+=1
        elif P:
            multi+=1
    assert zero<=m and single+2*multi<=h*m*(m-1)//2
    assert all(t<=h*j for j,t in enumerate(n))
    return single,multi,zero


def log_ent(C):
    n=sum(C.values())
    return log2(n)-sum(j*log2(j) for j in C.values())/n


def entropy(h,k,N,s):
    # Uniform injection into N disjoint unoriented blocks of size h.
    # M compresses the k records.  Candidate choices repeat some endpoints.
    candidates=[(i,t) for i in range(k) for t in range(h)
                if t==0 or (i+t)%2]
    labels=list(permutations(range(h)))
    mu=Counter()
    marginal=[Counter() for _ in range(k)]
    vm=Counter()
    ivm=Counter()
    v_dist=[Counter() for _ in candidates]
    best=defaultdict(int)
    allv=Counter()
    for blocks in permutations(range(N),k):
        for pi in product(labels,repeat=k):
            U=[tuple(h*b+z for z in p) for b,p in zip(blocks,pi)]
            M=sum((i+1)*(1+u[0])*(2+u[-1]) for i,u in enumerate(U))%(2**s)
            mu[M]+=1
            for i in range(k):
                marginal[i][M,U[i]]+=1
            for I,(i,t) in enumerate(candidates):
                V=U[i][t:]+U[i][:t]
                v_dist[I][V]+=1
                allv[V]+=1
                vm[V,M]+=1
                ivm[I,V,M]+=1
                best[V,M]=max(best[V,M],ivm[I,V,M])
    assert all(v==v_dist[0] for v in v_dist)
    n=len(candidates)
    gamma=log2(N**k/perm(N,k))
    assert sum(mu.values())==perm(N,k)*factorial(h)**k
    mi=[log_ent(mu)+log2(N*factorial(h))-log_ent(z) for z in marginal]
    assert sum(mi)<=s+gamma+1e-10
    iivm=log2(n)+log_ent(vm)-log_ent(ivm)
    ivm0=log_ent(mu)+log_ent(allv)-log_ent(vm)
    expr=sum(mi[i] for i,t in candidates)/n-ivm0
    assert abs(iivm-expr)<1e-10 and iivm<=h*(s+gamma)/n+1e-10
    p=sum(best.values())/sum(ivm.values())
    assert p*log2(n)<=iivm+1+1e-10
    return sum(ivm.values())


if __name__=='__main__':
    rng=Random(352)
    cases=0
    singles=multiples=zeros=0
    for r in [13,19,37,61]:
        for h in [1,2,6]:
            H=[a for a in range(1,r) if pow(a,h,r)==1]
            for _ in range(100):
                m=rng.randrange(4,11)
                forms=[(0,0),(1,0),(0,1)]
                while len(forms)<m:
                    if rng.randrange(5)==0:
                        a=rng.choice(H)
                        f=tuple(a*c%r for c in rng.choice(forms))
                    else:
                        f=(rng.randrange(r),rng.randrange(r))
                    forms.append(f)
                sy,mu,ze=incidence(r,h,forms)
                singles+=sy
                multiples+=mu
                zeros+=ze
                cases+=1
    print('affine lists / unique / multiple / zero',cases,singles,multiples,zeros)
    print('entropy atoms',sum(entropy(h,3,4,s)
                              for h in [1,2,3] for s in [1,2,3]))
    q=F(23,12)
    w=F(1,12)
    assert 1-q**2/4-w*q/2+w**2/4==w**2/2
    assert F(252,600)-F(5,12)==F(1,300)
    main=q-q**3/12-w*q*q/4+w*w*q/4-w**3/12
    base=F(4,3)-F(19,242)
    assert main==F(4343,3456)
    assert base==F(911,726)
    assert (main-F(12566,10000))*2**126>6
    assert (base-F(1254,1000))*2**126>6
    assert F(1254,1000)**2>F(11,7)
    w=F(2,23)
    c=F(4,3)-w+w*w*(2-w)/2
    assert (c-F(1,10**6))**2>F(11,7)
    assert w*(126-5)-F(252,24)==F(1,46)
    print('rational coefficients',base,main)
