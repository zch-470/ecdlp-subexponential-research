"""Exact moment and polynomial checks for the balanced random-arc bound."""
from fractions import Fraction as F
from math import factorial as fac, comb


def simplex(i,j,k):
    # Integral of x^i y^j (1-x-y)^k on the standard nonnegative triangle.
    return F(fac(i)*fac(j)*fac(k),fac(i+j+k+2))


def plus(*polys):
    out=[F(0)]*max(map(len,polys))
    for p in polys:
        for d,a in enumerate(p):
            out[d]+=a
    return out


def scale(c,p):
    return [c*a for a in p]


def times(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            out[j+k]+=x*y
    return out


def shift(n):
    return [comb(n,j)*2**(n-j)*(-1)**j for j in range(n+1)]


def evaluate(p,b):
    return sum(a*b**j for j,a in enumerate(p))


def main():
    delta2=2*(F(1,3)-F(1,4))
    x2=6*simplex(2,0,1)
    xy=6*simplex(1,1,1)
    D2=5*x2+4*xy
    tail=3*simplex(0,0,2)/10
    assert delta2==F(1,6) and x2==F(1,10) and xy==F(1,20)
    assert D2==F(7,10) and tail==F(1,40)
    I1=[0,F(1,2),F(1,2)]
    I2=[-delta2/4,F(1,2),F(1,4)]
    I3=[-D2/12-x2/4,F(1,2),F(1,6)]
    # -1/(96 beta) after the division by 4 beta.
    assert scale(480,plus(I1,scale(2,I2),I3,[-F(1,24)]))==[-100,960,560]
    assert 480*tail/12==1
    P=plus([-100,960,560],shift(5))
    H=[(2*d-3)*a for d,a in enumerate(P)]
    assert H==plus([300,-960,560],times([-6,-7],shift(4)))
    assert [d*H[d] for d in range(1,len(H))]==plus([-960,1120],times([10,35],shift(3)))
    left,right=F('1.31'),F('1.32')
    assert -F('.023')<evaluate(H,left)<0<evaluate(H,right)
    squared=2*evaluate(P,left)**2/(1920**2*left**3)
    assert evaluate(P,left)>0 and squared>F('1.040857')**2
    assert 2*2000**2<3840**2
    assert F('1.040857')-F('.023')*F('.01')/2000>F('1.04085')
    assert F('1.04085')**2>F(13,12)
    print("arc moments, polynomials and uniform bound 1.04085 verified")


if __name__=='__main__':
    main()

