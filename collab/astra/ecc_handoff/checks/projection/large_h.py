"""Finite-plane identities for h>=4. Small fields are checks of algebra only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, isqrt


def constants():
    root_lo,root_hi=F("1.25331"),F("1.2533142")
    assert root_lo**2<F("3.14159")/2<F(355,226)<root_hi**2
    assert root_lo-F(2,5)>F(17,20)
    assert F(1,5)+F(2,25)+F(16,125)+F(2,5)<1
    assert F(1)+F(2,5)+F(46,10)+root_hi+F(2**4,24*4**2*5**4)+F(4*2**3,24*4**5)<8
    assert F(300,24)>8+F(1,3)
    for h in range(4,8):
        a=1 if h==4 else 2
        gain=F(a**4,24*h**6)
        assert root_hi-gain+F(8,2**126)<root_lo
        if h==6:
            assert gain==F(1,69984) and root_hi-gain+F(8,2**126)<F("1.2533")
        assert 25*a*a<h**3
        assert a*5<=2*h


def toy(p,h,q):
    for r in (p,q):
        assert all(r%d for d in range(2,isqrt(r)+1))
    assert 16*q*q<p<25*q*q
    H=[x for x in range(1,p) if pow(x,h,p)==1]
    assert len(H)==h
    a=1 if h==4 else 2
    k=isqrt(a*a*((p-1)//h))//h
    assert 4<=k<q
    w=[(i,i*i%q) for i in range(k)]
    span=range(-2*(q-1),2*(q-1)+1)
    # The missing projective functional (0,1) annihilates (1,0).
    forbidden={(-x*pow(y,-1,p))%p for x in span for y in span if y}
    slopes=sorted(set(range(p))-forbidden)
    assert 2*len(slopes)>p+1
    cnt=[0]*(k+1)
    hits=Counter()
    maximum=0
    for pos,slope in enumerate(slopes):
        L=[(x+y*slope)%p for x,y in w]
        t=next(t for b in range(p) if 0 not in (t:=[(x+b)%p for x in L])
               and all((x+y)%p!=0 for x,y in combinations(t,2)))
        assert len({(x+y)%p for x,y in combinations_with_replacement(t,2)})==comb(k+1,2)
        for i,j,s in permutations(range(k),3):
            hits[i,j,s,(t[s]-t[j])*pow(t[i]-t[j],-1,p)%p]+=1
        bad=set()
        Q=[]
        for j in range(1,k):
            x=t[j]
            for i in range(j):
                y=t[i]
                for v in H[1:]:
                    inv=pow(1-v,-1,p)
                    qx=(y-v*x)*inv%p
                    qy=(y*y-v*x*x)*inv%p
                    assert (qy-qx*qx+v*(x-y)**2*inv**2)%p==0
                    Q.append((qx,qy))
                    if qy==0:
                        bad.add(-qx%p)
            dup=sum(comb(n,2) for n in Counter(Q).values())
            cnt[j+1]+=dup
            maximum=max(maximum,dup)
        assert len(bad)<h*k
        # For duplicate-Q kernels and three others also count successes over all (X,delta).
        if not dup and pos not in (0,len(slopes)//2,len(slopes)-1):
            continue
        vertical={-pow(x+y,-1,p)%p:-x*y*pow(x+y,-1,p)%p
                  for x,y in combinations(t,2)}
        N=comb(k,2)
        assert len(vertical)==N
        combined=legal=0
        for X in range(1,p):
            if X in vertical:
                # Both projections are zero at this one horizontal shift.
                d=vertical[X]
                # Only this shift can fail at a vertical intersection.
                good={(-qx-X*qy)%p for qx,qy in Q}
                valid_at_d=any((d+x+X*x*x)%p and
                               (d+x+X*x*x-v*(d+y+X*y*y))%p==0
                               for x,y in combinations(t,2) for v in H)
                assert d in good
                combined+=p-1+int(valid_at_d)
                legal+=p-len(bad)-int(d not in bad and not valid_at_d)
            else:
                good={(-qx-X*qy)%p for qx,qy in Q}
                combined+=len(good)
                legal+=len(good-bad)
        failure=1-F(combined,p*(p-1))
        changed=1-F(legal,(p-len(bad))*(p-1))
        bound=1-F(h*N,p)+F((h*h-1)*N*N,2*p*(p-1))+F(dup,p)
        assert failure<=bound
        assert abs(failure-changed)<=F(len(bad),p)
    assert maximum>0 and max(hits.values())<=1
    for j in range(2,k+1):
        assert F(cnt[j],len(slopes))<=F(4*comb(j,2)*(j-2)*(h-1)**2,p+1)
    print('p h q k, retained kernels, maximum duplicate Q pairs',
          p,h,q,k,len(slopes),maximum)


if __name__=='__main__':
    constants()
    for params in [(2017,4,11),(881,5,7),(937,6,7),(2297,7,11)]:
        toy(*params)

