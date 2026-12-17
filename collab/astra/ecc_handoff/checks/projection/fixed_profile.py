"""Exact piecewise integrals and finite integer checks for lifted_sums.md."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter

ZERO = F(0)
ONE = F(1)
H = F(4, 3)


def clip(x):
    return max(ZERO, min(ONE, x))


def profile(a, b, r):
    sa = clip(a-H*(1-r))
    sb = clip(b-H*(1-r))
    d = clip(min(a,b,(a+b)/2-H*r))
    return (1-sa/2)*(1-sb/2)*(1-d)


def radial(a, b):
    candidates = [ZERO, ONE]
    for width in (a,b):
        candidates += [1-width/H, 1-(width-1)/H]
    for y in (min(a,b), ZERO, ONE):
        candidates.append(((a+b)/2-y)/H)
    pts = sorted({x for x in candidates if 0<=x<=1})
    total = ZERO
    for l,r in zip(pts,pts[1:]):
        mid = (l+r)/2
        total += (r-l)*(profile(a,b,l)+4*profile(a,b,mid)+profile(a,b,r))/6
    return total


def path_integral(callback, pts):
    total = ZERO
    for l,r in zip(pts,pts[1:]):
        values = [radial(*callback(l+(r-l)*k/4)) for k in range(5)]
        total += (r-l)*sum(x*y for x,y in zip((7,32,12,32,7),values))/90
    return total


def check_constants():
    j1 = path_integral(lambda t:(t,ZERO),[ZERO,ONE])
    j2 = path_integral(lambda t:(ONE,t),[ZERO,F(1,3),F(5,9),ONE])
    j3 = path_integral(lambda t:(ONE+t,ONE+t),[ZERO,F(1,6),F(1,3),F(2,3),H])
    assert j1 == F(15,16)
    assert j2 == F(1662131,2799360)
    assert j3 == F(16157,155520)
    assert radial(ONE+H,ONE+H)==0
    total = j1+j2+2*j3
    assert total==F(4868183,2799360)
    print("integrals",j1,j2,j3,"sum",total)
    u = 2**126
    low = 1-F(1,10**5)
    assert low*(1+F(1,25*86**2))<1
    assert 1/(2*(low**2*F(3,8)-F(1,u*u)))-H < F(3,10**5)
    # q >= 2^125. Bound ln(q) by 125*0.7 at the lower endpoint only.
    q = 2**125
    root_min = 2**62
    eps = (4+4*125*F(7,10))/root_min
    mask = 4+2*254*F(7,10)
    assert 4*mask*(4*eps+F(9,4*q)+F(5,q*q-1))<F(1,10**12)
    # All omitted endpoint and counting errors fit these constants.
    assert (16*eps+F(16,u))*2 < F(1,10**12)
    coeff = F(612373,10**6)
    assert coeff**2 > F(3,8)
    bound = coeff*(total+5*F(6,10**5))+F(1,10**12)+F(4,u)
    assert bound < F(10652,10**4)
    print("looser cross-check with wider safety margins", float(bound))


def toy_lifts():
    # A cyclic Sidon example of period 13, with unique nonzero differences.
    v = 13
    A = {0,1,3,9}
    assert len({(a-b)%v for a in A for b in A if a!=b})==v-1
    assert len({(a+b)%v for a,b in combinations(A,2)})==6
    checks = 0
    for n in (32,33,34,35,36,37):
        h=F(n,2*v)
        widths = [ZERO,F(1,4),F(1,2),ONE,F(7,6),F(5,3),F(2),1+h]
        def window(a):
            return {x for x in range(-n,n) if (1-a)*v/2<=x<(1+a)*v/2 and x%v in A}
        ws = range(v-n//2, v-n//2+n)
        wd = range(-n//2, -n//2+n)
        for a in widths:
            p=window(a)
            minus={x for x in p if x+v in p}
            plus={x for x in p if x-v in p}
            raw=Counter(x+y for x in p for y in p if (x-y)%v)
            dropped=Counter(x+y for x in minus for y in plus if (x-y)%v)
            fs=set()
            for s in ws:
                assert raw[s]-dropped[s] == 2*int(bool(raw[s]))
                if raw[s]: fs.add(s%n)
            for b in widths:
                q=window(b)
                qminus={x for x in q if x+v in q}
                rawd=Counter(x-y for x in p for y in q if (x-y)%v)
                droppedd=Counter(x-y for x in minus for y in qminus if (x-y)%v)
                ds=set()
                for z in wd:
                    assert rawd[z]-droppedd[z]==int(bool(rawd[z]))
                    if a==b==1+h:
                        assert bool(rawd[z])==bool(z%v)
                    if rawd[z]: ds.add(z%n)
                for c in range(n):
                    neg={(c-x)%n for x in q}
                    pos={x%n for x in p}
                    represented={(x+y)%n for x,y in combinations(pos|neg,2)}
                    predicted=fs | {(x+c)%n for x in ds}
                    assert predicted-represented <= {(2*x)%n for x in pos&neg}
                    checks += 1
    print("integer lifted-window comparisons",checks)


if __name__=='__main__':
    check_constants()
    toy_lifts()
