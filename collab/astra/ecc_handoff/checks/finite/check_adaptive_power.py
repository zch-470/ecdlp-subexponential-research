"""Exact elementary numerical inequalities for the adaptive power bound."""
from fractions import Fraction as F
from math import factorial


def main():
    integral=sum(F((-1)**j*3**(3*j+1),6**j*factorial(j)*(3*j+1))
                 for j in range(16))
    a=F('1.62')
    assert integral>a
    assert 2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(6))+F(18,8*13*3**13)<F('.6932')
    assert 3**3*F('.6932')<(a*F('.651'))**3*16
    assert 8*4*F('.6932')<(a*F('1.74'))**3
    assert (3+a)<3*a
    b=F('1.29')
    p=F(1,2**50)
    assert 3*((b+1)*p*p+b**3*p/(2*(1-b*p*p)))<F(1,2**47)
    # r is a rational upper bound for b^(2/3).
    r=F('1.185023')
    assert r**3>b**2 and F('.651')*b*r<1
    val=b-F(3,8)*F('.651')*b*b*r-F(3,2)*F('1.74')*r/64**2-b/2**47-F(3,2**126)
    assert val>F('.8078')
    print('Taylor integral lower, final lower:',float(integral),float(val))


if __name__=='__main__':
    main()

