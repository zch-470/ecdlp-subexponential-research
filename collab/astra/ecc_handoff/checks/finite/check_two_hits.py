"""Rational checks of (F12), with explicit length budget for two kinds of endpoints."""
from fractions import Fraction as F

def check():
    u=2**126
    q=F(12,5)
    low=2*(F(1,3)+F(1,81))
    high=low+F(2,5)*F(1,3**5)/(1-F(1,9))
    assert F(69,100)<low<high<F(7,10)
    assert q*q/(2*low*(1-q/u))<5
    assert q*q/(8*low*(1-q/u))<2
    assert F(33,2048)*q*q/(1-q/u)<F(1,10)
    assert 2+32*F(10,9)<38
    c=F(7,20)
    k1=F(3,4)*6*c
    k2=F(3,8)*F(10,9)**2*c
    assert k1==F(63,40) and k2==F(35,216)
    assert F(73,4)-16==F(9,4)
    assert (F(73,4)-16)*(F(73,9)-1)==16
    for slope,base in [(k2*F(73,4),2*k2*F(73,4)),
                       (k1+k2*F(73,9),5*k1+2*k2*F(73,9))]:
        assert slope<=3 and base<=12
    p=F(1,6)+F(1,192)
    assert p==F(11,64)
    assert q*q/2+38*q/u<3 and q*q/(1-q/u)<6
    a=q-p*q**3/3
    b=3*q**2/2
    assert a==F(201,125) and b==F(216,25)
    print("two-hit bound coefficients", a,b)
    for den,threshold in [(25,F(1262,1000)),(64,F(14729,10000)),(4096,F(16058,10000))]:
        assert a-b*(F(1,den)+F(4,u))-F(13,u)>threshold
        print("S/u <= 1/%s: strictly above" % den,threshold)
    assert F(8,9)**2*2>(F(12553,10000)+F(1,576)+F(8,u))**2

if __name__=="__main__":
    check()

