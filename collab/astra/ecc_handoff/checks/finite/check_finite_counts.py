"""Counts only. No group, point, curve, field arithmetic or target data."""
from math import gcd, isqrt, log2, prod, sqrt

n=259
L0=(n-1).bit_length()
B=65537
a=17
g8=3
d8=8
d12=19


def l2ceil(x):
    return (x-1).bit_length()


def csqrt(x):
    return isqrt(x-1)+1


def ceil_fifth_root(x):
    lo,hi=0,1
    while hi**5<x:
        hi*=2
    while hi-lo>1:
        t=(lo+hi)//2
        if t**5<x:
            lo=t
        else:
            hi=t
    return hi


def verify():
    assert a==csqrt(n)
    assert d8==csqrt((2*n+L0-1)//L0)
    assert d12==csqrt((12*n+L0-1)//L0)
    assert g8==(a+d8-1)//d8 and 1==(a+d12-1)//d12
    assert B==1+2**(2*((n+2*a-1)//(2*a)))
    assert B**15<2**255<2**256+2**129+1<B**16
    assert 40**5>10119**2 and 40**5<10120**2
    assert 40**5*10120**3>10119**5
    for m,b in [(16,212),(30,399),(32,425)]:
        assert 10121**m>1<<b
    H=(2*d8)*(4*B)**2//12
    Nf=48**6*(H+1)**g8
    assert H==91628765205 and Nf>1<<142
    print('main, three shells + three balls, log2 product floor',log2(Nf))
    for v,s,variant,j,rank,power in [(1,0,'v1',8,34,263),(15,120,'v1',8,630,311),
                                    (16,112,'v1',8,656,312),(16,48,'R',9,368,441)]:
        depth,dim,prod=short_box(v,s,variant)
        assert (depth,dim)==(j,rank)
        assert 1<<power <prod<1<<(power+1)
    lower_v1()
    assert 40*2<4*17*L0<9*40*2
    Bp=1+2**(2*((n+2*d8-1)//(2*d8)))
    assert Bp==2**34+1 and Bp**6>1<<204
    assert 3*10**4*(B**4)**5>1<<334
    verify_all_bases()
    X=sqrt(n*log2(n))
    print('leading sqrt8 and sqrt12',sqrt(8)*X,sqrt(12)*X)
    print('core log2 products',6*log2(B)+8*log2(n),
          6*log2(B)+19/2*log2(n),10*log2(B),2*log2(Bp)+8*log2(n))


def short_box(v,s,variant):
    # Drop every precision addition, positive frequency factor and other
    # constraint except the initial ball and one R statistic in each round.
    if variant=='v1':
        m=2*v
        precision=16*1024*(5*v+32)
    else:
        m=v
        precision=(16+2*L0)*256*n*n*(5*v+2*L0+40)
    B0=64*8*precision**2
    W=2*B0
    j=0
    product=m*B0**2+1
    b=l2ceil(W)
    while 3**j*b>5**j:
        A=ceil_fifth_root(W)
        A+=A%2
        T=A**2+1
        product*=m*(4*T)**2//12+1
        W=ceil_fifth_root(40**5*W**3)
        assert W>=10120
        j+=1
    lower=s+2*v+2*m*j
    assert j>=(8 if variant=='v1' else 9)
    assert product>1<<199
    print(variant,'v',v,'m',m,'rounds >=',j,'rank N >=',lower,
          'log2 lower product',log2(product),'terminal-cube log2',log2(10121)*m)
    return j,lower,product


def verify_all_bases():
    # Arithmetic and rank estimates independent of B, g, d.
    assert sum(gcd(i,210)==1 for i in range(210))==48
    assert 3*(5**6)>225*16
    ps=[u for u in range(2,80) if all(u%v!=0 for v in range(2,u))]
    assert len(ps)==22
    assert 803*prod(u-1 for u in ps)<100*prod(ps)<900*prod(u-1 for u in ps)
    assert 3*2**36>1800*(22+2**22)
    assert 2*(64+52+14)>256
    assert 8*(48+36+10+2)>767
    # Sixteen-dimensional ball lower bound, using pi>3.
    assert 256*3**8*4**16>40320*5**16
    assert (2*256**2-6)*25>3*(4*256+15)**2
    # Compare the raw low slots and top slots for small d.
    for target,c in [(14,72),(10,56)]:
        for d in range(1,5):
            g=(target+d-1)//d
            assert 16*g*((d+3)//4)+2*d>=c
        assert 16*((target+3)//4)+2*5>=c


def lower_v1():
    k=15
    s=k+14
    J=a*(B-1)**2//4
    assert J==(4*2**15)**2+(2**15)**2
    HC=k*csqrt(J)
    e0=(HC+2)**2*15*B**2
    K=128*s*s*(e0+1)
    C=(4*K+B*B-1)//(B*B)
    J0=C*C+1
    N=1+3*K*J0
    W=3*J0
    assert K>1<<94 and C>1<<64 and J0>1<<129 and N>1<<225
    assert 255*W>1<<138
    print('v1 K,C,J0,N and CRT height bit lower bounds')
    for name,value in [('K',K),('C',C),('J0',J0),('N',N),('255 W',255*W)]:
        print(name,value,'log2',log2(value))


if __name__=='__main__':
    verify()
