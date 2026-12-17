"""Pure combinatorics of random disjoint blocks and entropy.
No groups, curves, or search algorithms are implemented.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, log2, perm


def toy(h,k,N,s):
    # Symbol v encodes one of h! orderings of an unnamed block.
    orders=list(permutations(range(h)))
    p=factorial(h)
    directions={(idx,t):orders.index(order[t:]+order[:t])
                for idx,order in enumerate(orders) for t in range(h)}
    keys=list(product(range(k),range(h)))
    all_counts=Counter()
    used=Counter()
    true={key:Counter() for key in keys}
    for blocks in permutations(range(N),k):
        for pos in product(range(p),repeat=k):
            labels=[p*b+i for b,i in zip(blocks,pos)]
            # Arbitrary path consistency predicate and small status.
            ok=sum((u+7)*(j+1) for j,u in enumerate(labels))%11<8
            code=sum((u**2+j+13)*(3*j+1) for j,u in enumerate(labels))%(2**s)
            M=code if ok else -1
            all_counts[M]+=1
            for b in blocks:
                used[M,b]+=1
            for i,t in keys:
                v=blocks[i]*p+directions[pos[i],t]
                true[i,t][M,v]+=1
    total=perm(N,k)*p**k
    assert sum(all_counts.values())==total
    assert 30*k<=2*N
    gamma=log2(N**k/perm(N,k))
    assert gamma<4
    tests=0
    for conditional in [False,True]:
        # At a frozen prefix condition on successful selection.
        T=sum(c for M,c in all_counts.items() if not conditional or M!=-1)
        cost=s+log2(total/T) if conditional else s+1
        total_kl=0
        worst=0
        for key in keys:
            kl=0
            deficit=0
            for M,c in all_counts.items():
                if conditional and M==-1:
                    continue
                for v in range(N*p):
                    # True = t/T, ideal = z/[T*(N-k)*p], reference = c/[T*N*p].
                    t=true[key][M,v]
                    z=c-used[M,v//p]
                    assert 0<=z<=c
                    if t:
                        kl+=t/T*log2(t*N*p/c)
                    # Twice the worst possible one-sided excess over all tests.
                    deficit+=max(0,z-2*t*(N-k)*p)
                    tests+=1
            value=deficit/(T*(N-k)*p)
            assert value<=kl+1e-10
            total_kl+=kl
            worst+=value
        assert total_kl<=h*(cost+gamma)+1e-10
        print('h,k,N,s,conditional',h,k,N,s,conditional,
              'deficit / sum KL / budget',round(worst,5),round(total_kl,5),
              round(h*(cost+gamma),5))
    return total,tests


def constants():
    def phi(w):
        return F(4,3)-w+w*w*(2-w)/2
    assert phi(F(1,12))==F(4343,3456)
    assert F(3,4)*(1-F(1,15))==F(7,10)
    q=F(127,64)
    beta=(F(255,50)+F(252,200))/119
    assert beta==F(159,2975)
    assert 119*2**126>64*(F(252,200)*2**126+4)
    y=phi(2-q)-q*F(1,100)**2/4-beta*q*q/4-q*q/800
    assert y==F(147439741783,116981760000)
    assert (y-F(12603,10000))*2**126>8
    q=F(23,12)
    beta=F(252,121*4096)
    y=phi(2-q)-q*F(1,20)**2/4-beta*q*q/4-q*q/(8*1024)
    assert y==F(13430253011,10705305600)
    assert (y-F(125454,100000))*2**126>8
    print('exact coefficients verified')


if __name__=='__main__':
    constants()
    seq=[toy(h,2,37,s) for h,s in [(1,1),(2,3),(3,4)]]
    print('hidden tuples / tested outcomes',sum(x[0] for x in seq),sum(x[1] for x in seq))
