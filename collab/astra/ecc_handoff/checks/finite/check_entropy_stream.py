"""Tiny block entropy chains and exact finite coefficient tests. No group routines."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, log2, perm


def entropy(table):
    total=sum(table.values())
    return log2(total)-sum(z*log2(z) for z in table.values())/total


def precompute(N,h,k):
    # A fixed value of the disjoint future pool is public to the test.
    K=factorial(h)
    orders=list(permutations(range(h)))
    permuted={(pos,lam):orders.index(order[lam:]+order[:lam])
              for pos,order in enumerate(orders) for lam in range(h)}
    T=perm(N,k)*K**k
    selection=[]
    for blocks in permutations(range(N),k):
        for pos in product(range(K),repeat=k):
            u=tuple(K*a+j for a,j in zip(blocks,pos))
            if (sum((j+2)*z for j,z in enumerate(u))%19 not in (0,5)):
                continue
            # Two-bit cut state, and an arbitrary adaptive test of earlier slots.
            M=sum((3*j+7)*(z+1)**2 for j,z in enumerate(u))%4
            selection.append((u,blocks,M))
    masked=[[Counter() for _ in range(h)] for _ in range(k)]
    # (mask,!): continued path re-read exactly these old positions.
    # masks excluding i correspond to the possible unique-failure paths.
    pool=(N*K+1,N*K+3,N*K+7)
    def run(u,M,v):
        z=v+M+pool[0]
        mask=0
        for f in pool[1:]:
            slot=(z+f)%(k+1)
            if slot==k:
                z+=3*M+2
                continue
            mask|=1<<slot
            z+=u[slot]+3*f
        return mask if z%3 else -1
    target_masks=Counter()
    for u,blocks,M in selection:
        for i in range(k):
            for lam in range(h):
                v=K*blocks[i]+permuted[u[i]%K,lam]
                mask=run(u,M,v)
                if mask>=0 and not (mask>>i)&1:
                    masked[i][lam][mask]+=1
        for v in range(N*K):
            if v//K not in blocks:
                mask=run(u,M,v)
                if mask>=0:
                    target_masks[mask]+=1
    return T,selection,masked,target_masks


def toy(N,h,k):
    assert 15*k<=N
    K=factorial(h)
    T,selection,real,ideal=precompute(N,h,k)
    total=len(selection)
    state=Counter(M for u,blocks,M in selection)
    # Equalities valid in bits for each fixed permutation.
    base=2+log2(T/total)
    checks=0
    for pi in permutations(range(k)):
        earlier=0
        table=state
        cum=0
        for j,i in enumerate(pi):
            joint=Counter((M,tuple(u[a] for a in pi[:j+1]))
                          for u,blocks,M in selection)
            kl=log2(K*(N-j))-entropy(joint)+entropy(table)
            assert kl>=-1e-11
            cum+=kl
            table=joint
            for lam in range(h):
                for d in range(k):
                    # Include the independent acceptance probability (l+1)/(d+1).
                    def thinned(tab,den):
                        return F(sum((1+bin(mask).count("1"))*count
                                     for mask,count in tab.items()
                                     if not mask & ~earlier and bin(mask).count("1")<=d),
                                 den*(d+1))
                    a=thinned(ideal,total*K*(N-k))
                    b=thinned(real[i][lam],total)
                    assert float(a-2*b)<=kl+1e-10
                    checks+=1
            earlier|=1<<i
        assert abs(cum-log2(T/total)-entropy(state))<1e-10
        assert cum<=base+1e-10
    for i in range(k):
        for mask in range(1<<k):
            if mask&(1<<i):
                continue
            numerator=sum(all(order.index(j)<order.index(i)
                              for j in range(k) if mask&(1<<j))
                          for order in permutations(range(k)))
            assert numerator*(1+bin(mask).count("1"))==factorial(k)
    print('N,h,k / selected / total / tests',N,h,k,total,T,checks)


def constants():
    u=2**126
    assert F(8,9)**2*2>(F(12544,10000)+F(1,384)+F(8,u))**2
    assert F(4,1)**2/10>(F(12559,10000)+F(9,10)*F(10001,10**6)+F(8,u))**2
    assert F(8,9)**2*2>(F(1255,1000)+F(8,9)*(F(1,512)+F(1,10**6))+F(8,u))**2
    assert 2*(126+3)**2*10**6<u
    assert F(3,4)*(1-F(1,15))==F(7,10)
    assert F(4,3)**2/F(9,8)>F(11,7)
    assert F(1,128)-F(3,u)>F(1,256)
    assert F(1,128)/(1-F(3,u))<F(1,64)
    assert F(1,8)-F(3,u)>F(1,9)
    for m in range(3,300):
        assert sum(i-1 for i in range(1,m))==(m-1)*(m-2)//2
        # A rational lower bound on z^(1/4), without transcendental rounding.
        M=m-1
        t=1<<48
        from math import isqrt
        lhs=sum(l*(t-isqrt(isqrt(l*t**4//M))) for l in range(1,M+1))
        assert 18*lhs<=t*M**2
    print('rational bounds and convex sums verified')


if __name__=='__main__':
    constants()
    toy(46,1,3)
    toy(31,2,2)
