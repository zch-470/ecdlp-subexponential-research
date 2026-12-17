"""Fixed rational error ledger for the two versions of the displayed bound."""
from fractions import Fraction as Q
from math import factorial

def upper_exp(x):
    n=25
    total=sum(x**j/factorial(j) for j in range(n+1))
    return total+x**(n+1)/factorial(n+1)/(1-x/(n+2))

def verify():
    u=2**126
    q=2**125
    l=Q(69,100)
    h=Q(70,100)
    assert upper_exp(l)<2<sum(h**j/factorial(j) for j in range(10))
    # Estimate decreasing functions of q only after using N<3q^2.
    c=1-Q(55,10**7)
    assert c*c*Q(5,14)>Q(1,4)
    assert c*(1+1/(25*Q(86)**2))<1 and 125*l>86
    assert (q*q-1)*3>Q(q*q,1)/(c*c*Q(5,14))
    b1=1/(2*(c*c*Q(3,8)-Q(1,u*u)))
    b2=1/(2*(c*c*Q(5,14)-Q(1,u*u)))
    assert b1-Q(4,3)<Q(15,10**6) and b2<Q(1401,1000)
    rho=(4+4*125*h)/(2**62*Q(1414,1000))
    mask=2+4*h+250*h
    assert Q(1414,1000)**2<2 and Q(1415,1000)**2>2
    spec=64*Q(3,8)*rho*mask+Q(16,q)+Q(5,q*q-1)
    assert spec<Q(3,10**13)
    delta=(1+2*Q(1415,1000))*Q(3,10**13)*10**6
    assert delta<Q(115,10**8)
    eps1=Q(172,10**7)
    eps2=Q(22,10**7)
    for b,limit,eps in [(b1,Q(9,10**7),eps1-Q(15,10**6)),
                        (b2,Q(94,10**8),eps2)]:
        shift=2*b*(Q(1,3*10**6)+Q(1,u*u))
        assert shift<limit
        assert delta+limit+Q(10,u*u)+Q(16,q)<eps
    assert 2*(1+b1)<Q(46667,10**4)
    assert 2*(1+b2)*Q(598,1000)<3 and Q(598,1000)**2>Q(5,14)
    assert (16*rho+Q(16,u))*2<Q(1,10**12)
    assert 400*Q(3,8)==150
    J=Q(4868183,2799360)
    fixed=Q(61237244,10**8)*(J+Q(46667,10**4)*eps1)+Q(1,10**12)+Q(150,u)
    assert Q(61237244,10**8)**2>Q(3,8)
    assert fixed<Q(1065,1000)
    print("uniform spectral error <",float(spec))
    print("fixed-center finite coefficient <",float(fixed))
    m=Q(4178940032513,4702924800000)
    ratio=Q(1000006,10**6)
    assert (1+Q(1,q*q-1))/c<ratio
    rem=3*eps2+Q(1,10**12)+Q(150,u)
    upper=Q(1062074,10**6)
    assert (upper-rem)**2>ratio**2*Q(10,7)*m**2
    print("moving-center finite coefficient <",float(upper))
    # pi > 3.14159, pi < 355/113. The first birthday sample is free.
    assert (Q(10621,10**4)/Q(8475,10**4)+Q(1,3*u))**2<Q(314159,200000)
    assert Q(355,226)<(Q(8,9)*Q(1414,1000)-Q(54,u))**2
    assert Q(239,100)*c*Q(597,1000)>Q(1415,1000)
    assert Q(47,20)**2*c**2*Q(10,27)>Q(143,100)**2>2
    assert 6*Q(10,27)<3 and 6*c**2*Q(10,27)-Q(6,u*u)>2
    assert 12*Q(10,27)<5 and 12*c**2*Q(10,27)-Q(12,u*u)>4
    assert (Q(105754,10**5)/Q(8438,10**4)+Q(1,3*u))**2<Q(314159,200000)
    print("relative count gap > 15.62% with two lifts, finite addition threshold above birthday")
    print("rational checks passed")

if __name__=="__main__":
    verify()

