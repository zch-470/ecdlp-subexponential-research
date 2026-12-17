"""Uniform algebraic certificate for the no-reread adaptive power law."""
from fractions import Fraction as F
from math import isqrt,ceil


def floor12(x):
    return F(int(10**12*x),10**12)


def small():
    a=F(1,50)
    v0=F(1,100)
    f=F(1)
    M=v0*v0
    area=F(0)
    for j in range(250):
        M+=((j+F(1,2))*a+2*v0)*a*f
        new=floor12(f*(1-M*a))
        assert 0<new<=f*(1-M*a)<f
        area+=a*(f+new)/2
        f=new
    assert area>F('1.741') and area-v0>F('1.73')
    print("small-step integral",float(area))


def grid():
    vals=[]
    for j in range(27):
        v=F(1,100)*F(6,5)**j
        z=v**3
        d=1+F(isqrt(int(2*z*10**16)),10**8)+z
        assert d>=1 and (d-1-z)**2<=2*z
        k=ceil(5/v)
        assert (k+1)*v<5*F('1.75')
        a=F(1)
        w=z
        U=F(0)
        for p in range(1,k+1):
            # y=(b_p-b_{p-1})/(b_p+b_{p-1}) for b_p=1+d(a_p-1).
            y=p*w*d/(2+2*d*(a-1)+p*w*d)
            assert 0<=y<1
            val=2*sum(y**(2*i+1)/(2*i+1) for i in range(1 if y<F(1,50) else 16))
            U+=floor12(val/p)
            w,a=floor12(2*w/(2*a+p*w)),a+p*w
        vals.append(U/v**2)
    assert min(vals)>F('1.761')
    assert F(12,11)*v>=F(6,5)
    print("grid minimum",float(min(vals)), "nodes",len(vals))


def bounds():
    assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(5))+F(18,8*11*3**11)<F('.6932')
    V3=4*F('.6932')
    c=F('.61')
    for z,l in [(F(1),F('1.73')),(F(10,11),F('1.75')),(F(12,11),F('1.75'))]:
        assert V3*((z**3+2)/(4*l*z))**3<c**3
    assert V3<(2*F('1.2')*c)**3
    b=F('1.34')
    rho=F(1,2**50)
    assert 5*((b+1)*rho*rho+b**3*rho/(2*(1-b*rho*rho)))<F(1,2**46)
    r=F('1.21545')
    assert r**3>b**2 and c*b*r<1
    val=b-F(3,8)*c*b*b*r-b/2**46-F(3,2**20)
    assert val>F('.8407')
    assert 1-F(3,8)*c-F(1,2**46)-F(3,2**20)>F('.7712')
    n=2**20+3
    assert 2**200*(1+n+n*(n-1)//2)<2**252
    print("uniform lower",float(val))


if __name__=='__main__':
    small()
    grid()
    bounds()

