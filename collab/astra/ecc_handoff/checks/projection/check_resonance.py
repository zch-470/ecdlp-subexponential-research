"""Exact interval tests for N=3v, N=3v +/- 1 or 2, and the cyclic Sidon obstruction."""
from fractions import Fraction as F
from collections import Counter
from moving_profile import integral


def test(q,A,h):
    v=q*q-1
    N=3*v+h
    lookup={(x-y)%v:(x,y) for x in A for y in A if x!=y}
    assert len(A)==q and len(lookup)==q*(q-1)
    assert all((z in lookup)==bool(z%(q+1)) for z in range(v))
    def delta(z):
        if z%v in lookup and (z-h)%v in lookup:
            x,y=lookup[z%v]
            a,b=lookup[(z-h)%v]
            assert (x-a-h-y+b)%v==0
            return (x-a)%v
    if h:
        counts=Counter(delta(z) for z in range(v))
        for w,c in counts.items():
            if w is not None:
                assert c<=(q if w==0 or w==h%v else 1)
    cases=0
    values=[]
    for z in range((N-v)//2+1,(N+1)//2):
        w=delta(z)
        if w is None:
            assert delta(N-z) is None
            twice_u=v
        else:
            assert delta(N-z)==(h-w)%v
            twice_u=min((2*w-h)%(2*v),(h-2*w)%(2*v))
        twice_r=2*z-(N-v)
        assert 0<twice_r<v
        values.append(min(twice_u,twice_r))
        for m in range((N+1)//2,N//2+v+1):
            # Actual integer widths; z and N-z bound the two candidate differences.
            l=(v-m+1)//2+(m%3-1)
            r=l+m
            def hit(d):
                if d%v not in lookup:
                    return set()
                left=max(l,l+d)-lookup[d%v][0]
                right=min(r,r+d)-lookup[d%v][0]
                return {x%v for x in range(left,right)}
            miss=v-len(hit(z)|hit(z-N))
            first=min(v,max(0,m-z))
            second=min(v,max(0,m+z-N))
            antipodal=max(0,v-first-second)
            twice_excess=max(0,min(twice_r,twice_u)-abs(2*m-N-v))
            if w is None:
                assert 2*(miss-antipodal)>=twice_excess
            else:
                assert 2*(miss-antipodal)==twice_excess
                if not h:
                    assert miss==antipodal
            cases+=1
    if h:
        assert sum(F(x*x,4*v*v) for x in values)>=F(v,96)-F(q+3,16)
    return cases


def main():
    sets=[(3,[0,1,3]),(4,[0,1,3,7]),(5,[0,1,3,11,20]),
          (7,[0,1,3,15,20,38,42]),(8,[0,1,3,7,15,20,31,41]),
          (9,[0,1,3,9,22,27,34,38,66])]
    cases=sum(test(q,A,h) for q,A in sets for h in (-2,-1,0,1,2))
    print('integer arc identities tested',cases)
    # Arithmetic from the stated single-lift area; no numerical fitting.
    half=F(1,2)
    area=(2*half**3/6)/6
    assert area==F(1,144)
    x=F(1,4)
    assert x*x/2-4*x**3/3==F(1,96)
    assert integral('balanced',F(3,2))==F(586111997,637009920)
    J=F(586111997,637009920)-area
    assert J==F(581688317,637009920)
    margin=3*F('1.9e-6')+F('1e-12')+F(150,2**126)
    assert (F('1.054426')-margin)**2>(1+F(1,2**250-1))*F(4,3)*J**2
    print('area and coefficient',J,float(J)*(4/3)**.5)


if __name__=='__main__':
    main()

