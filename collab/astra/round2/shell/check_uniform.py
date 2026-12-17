"""Small algebraic checks for uniform.md, not asymptotic prime tests."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def test_leaf():
    projections = 0
    for m in range(301,8000,2):
        a = isqrt(2*m)
        a -= 1-a%2
        heights = {t:2*m-(a-2*t)**2 for t in range(1,7)}
        for u in heights.values():
            assert u > 0 and u%4==1
        for r in (1,3,5,7,15,105,165,1155,5005):
            for triple in ((1,2,3),(4,5,6)):
                assert max(r//gcd(heights[t],r) for t in triple)**3 >= r
        for s,t in product(range(1,4),range(4,7)):
            u,v=heights[s],heights[t]
            assert 4*(t-s)*(a-t-s)==v-u
            assert (u+(a-2*s)**2)//2==m
            projections+=1
    print("two groups of three", projections)


def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))


def scan(m,k,h):
    if k>4:
        a=isqrt(m)
        a-=((a-int(m%2==0))%2)+2
        for x in (a,a-2):
            u=m-x*x
            if u>0:
                assert u%2
                res=scan(u,k-1,h)
                if res:
                    return (x,*res)
        return None
    e=(m&-m).bit_length()-1
    odd=m>>e
    a=isqrt(2*odd)
    a-=1-a%2
    for t in range(1,7):
        z=a-2*t
        if z<0:
            continue
        u=2*odd-z*z
        y=isqrt(u)//2
        for i in range(1,2*h):
            b=2*(y-i)
            p=u-b*b
            if not prime(p):
                continue
            assert p%4==1
            c=next(c for c in range(1,isqrt(p)+1,2) if isqrt(p-c*c)**2==p-c*c)
            d=isqrt(p-c*c)
            v=((z+c)//2,(z-c)//2,(b+d)//2,(b-d)//2)
            for _ in range(e):
                j,l,r,s=v
                v=j+l,j-l,r+s,r-s
            return v
    return None


def test_witnesses():
    good = errors = 0
    for k in range(4,10):
        for j in range(500):
            m=(j*239+1000+10**(2**(k-3))) << (j%10)
            z=scan(m,k,2)
            if z:
                assert len(z)==k and sum(x*x for x in z)==m
                assert gcd(*z)&(gcd(*z)-1)==0
                good+=1
            else:
                errors+=1
    print("certificate checks",good,"toy misses",errors)


def test_constants():
    # Exact normalized exponent for the depth-dependent factor 32.
    power=F(0)
    tests=0
    for k in range(4,1025):
        e=1 << (k-3)
        if k>4:
            power+=F(2,e)
        assert power==1-F(2,e) and power<1
        assert e==2*(1 << (k-4))
        tests+=1
    # The upper window log H exponent 3/4 fits the smallest log-height
    # exponent 9/10 multiplied by the local upper-window exponent 9/10.
    assert F(3,4)<F(9,10)**2
    assert sum(1<<j for j in range(5))==31<32
    print("uniform recurrences",tests)


def test_moments():
    count=0
    # Compare with exact square inequalities rather than float sqrt(8).
    for k in (4,5,8,20,40):
        a=1 << (k-4)
        for s in [F(1,2),1,2,3,a,2*a,3*a,4*a,5*a]:
            x=F(s,a)
            a2=(2*x+2)**2 >= 8*x*x
            b2=x<=1 or (x-1)**2 <= 2
            assert a2==b2
            a8=x<=1 or 8*(x-1)**2 <= 4*x*x
            b8=x<=2 or (x-2)**2<=2
            assert a8==b8
            count+=1
    print("growth-moment threshold checks",count)


def test_mixed_tree():
    # The hybrid proof only counts a pruned subtree. It does not assume
    # independence between the branches explored by the actual program.
    checked=0
    for k in range(5,11):
        for ell in range(1,k-3):
            full=3**ell
            for _ in range(k-4-ell):
                full*=2
            assert full == (1 << (k-4))*F(3,2)**ell
            j=3
            explored={path for path in product(range(j+1),repeat=k-3)}
            pruned=set(product(*([range(2)]*(k-3-ell)+[range(j+1)]*ell)))
            assert pruned <= explored
            assert len(pruned)==(1 << (k-3-ell))*(j+1)**ell
            checked+=1
    print("mixed-tree exponents and subset checks",checked)
    excluded=0
    for p in (5,7,11,13,17,19,23):
        for m,a in product(range(p),repeat=2):
            for j in (5,17,31,113):
                count=sum((m-(a-2*t)**2)%p==0 for t in range(j+1))
                assert count<=F(2*(j+1),p)+2
                excluded+=1
    print("small-real-conductor exclusions",excluded)


if __name__=="__main__":
    assert __debug__
    test_leaf()
    test_witnesses()
    test_constants()
    test_moments()
    test_mixed_tree()
    print("PASS")

