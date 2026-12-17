"""Finite rational ledger and tiny state experiments for section 6.5."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import log2

def ledger():
    u=2**127
    for s,w,b,K,lo,byte in [
        (F(43,2),F(429,5000),F(23,12),F(3),F(1253547,10**6),457*10**36),
        (F(104),F(829,2000),F(5,3),F(12,5),F(1057948,10**6),221*10**37),
    ]:
        assert (251*w-s)*u>260
        assert 1+b*b/(2*(1-b/u))<K
        eps=K/(32*F(69,100)*251)
        assert 1-b*b/4-w*b/2+w*w/4>eps
        area=b-b**3/12-w*b*b/4+w*w*b/4-w**3/12-b*eps
        assert area>lo
        assert s*u/8>byte
        if s==104:
            assert lo-F(6,u)>F('1.05754')
        else:
            assert (lo-F(6,u))**2>F(355,226)
        print("S/u, certified tail coefficient, strict byte comparison",
              s,area,byte)

def small(h):
    # Each of four positions emits an oriented anonymous symbol.
    # The group of hypotheses is the position of the unique pair and its twist.
    m=4
    R=6
    def output(labels):
        state=0
        for j,(b,d) in enumerate(labels):
            state=(3*state+b+d)%4
            if j==1 and state==1:
                return (0,1,0)
            if j>=2 and state==3:
                return (j-1,j,d)
        return None
    base=Counter()
    for blocks in permutations(range(R),m):
        for orient in product(range(h),repeat=m):
            base[output(list(zip(blocks,orient)))]+=1
    base_size=sum(base.values())
    total_ref=F(0)
    total_sim=F(0)
    tests=0
    for j in range(1,m):
        ref=Counter()
        avoided=Counter()
        match=Counter()
        keys=[(i,j,a) for i in range(j) for a in range(h)]
        for blocks in permutations(range(R),m-1):
            for orient in product(range(h),repeat=m-1):
                labels=list(zip(blocks,orient))
                for i,_,a in keys:
                    u,d=labels[i]
                    raw=labels[:j]+[(u,(d+a)%h)]+labels[j:]
                    match[i,j,a]+=int(output(raw)==(i,j,a))
                for b in range(R):
                    if b in blocks[j:]:
                        continue
                    for a in range(h):
                        y=output(labels[:j]+[(b,a)]+labels[j:])
                        ref[y]+=1
                        if b not in blocks[:j]:
                            avoided[y]+=1
                    tests+=1
        assert avoided==base
        size=sum(ref.values())
        Dj=R-(m-j-1)
        assert F(base_size,size)==1-F(j,Dj)
        a0=sum(F(base[k],base_size) for k in keys)
        aq=sum(F(ref[k],size) for k in keys)
        total_ref+=aq
        total_sim+=a0
        assert aq<=a0+F(j,Dj)
        for key in keys:
            p=match[key]/(base_size//((R-m+1)*h))
            q=ref[key]/size
            assert 0<=p<=1 and 0<=q<=1
            assert not p or q
            if 0<q<1:
                kl=sum(x*log2(x/y) for x,y in [(p,q),(1-p,1-q)] if x)
                for A in (2,3,11):
                    assert kl+1e-13>=p*log2(A)-log2(1+(A-1)*q)
    assert total_sim<=1
    assert total_ref<=total_sim+sum(F(j,R-(m-j-1)) for j in range(1,m))
    print("directions, simulation and reference masses, block cases",h,total_sim,total_ref,tests)

if __name__=="__main__":
    ledger()
    for h in (1,2):
        small(h)

