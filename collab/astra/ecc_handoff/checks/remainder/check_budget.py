"""Fixed checks for the asymptotic remainder. No curve or group inputs."""
from fractions import Fraction as F
from math import isqrt, ceil, floor, log2, sqrt
from random import Random
from itertools import product

if not __debug__:
    raise RuntimeError("Run without optimization so that assertions execute.")
rng = Random(261202490)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def integer_ceil_sqrt(n):
    return isqrt(n-1)+1


def budgets():
    for n in range(12, 60012, 3):
        L = log2(n)
        L0 = (n-1).bit_length()
        X = sqrt(n*L)
        a = integer_ceil_sqrt(n)
        d = integer_ceil_sqrt((2*n+L0-1)//L0)
        g = (a+d-1)//d
        b = log2((1 << (2*((n+2*a-1)//(2*a)))) + 1)
        alpha = d*sqrt(L/n)
        eps = g-a/d
        sigma = b-n/a
        left = (2*g*b+d*L)/X - sqrt(8)
        right = (alpha-sqrt(2))**2/alpha + 2*eps*sqrt(n)/(a*sqrt(L)) + 2*sigma*g/X
        assert abs(left-right) < 4e-15 and left > -1e-14
        assert 0 <= eps < 1 and -1e-12 <= sigma <= 2+2**(-n/a)/0.693148+1e-9
    for t in [3,4,5,8,13,21,34,55,89]:
        for side in (0,1):
            L = 2*t*t+side
            n = 1 << L
            a = integer_ceil_sqrt(n)
            d = integer_ceil_sqrt((2*n+L-1)//L)
            g = (a+d-1)//d
            assert g == t+side
            assert (g*d-a)*t <= d if not side else (g*d-a)*t >= d*(t-1)
    for P,Q,upper in [(62,28,83331),(30,40,69283),(40,27,65727),(40,24,61968),
                      (40,18,53666),(40,17,52154)]:
        assert (upper-1)**2 < 4*P*Q*10**6 <= upper**2
    gamma = -1 + 2*(log2(3)+8)/log2(F(5,3))
    gamma12 = (gamma+1)/2
    delta = sqrt(F(5,6))
    c = 2*sqrt((36+4/delta)*(15+2*delta))
    assert abs(c-12*sqrt(15)-4*sqrt(2)) < 1e-12
    assert c < 2*sqrt(680) < 53
    print("parameter identities: 20000, oscillation tests: 18, rounded coefficients: 6")
    print("Gamma_8, Gamma_12, sqrt(2)*Gamma_8:",gamma,gamma12,sqrt(2)*gamma)
    print("one base / two bases:",2*sqrt(680),c)


def matrix_check(A,M):
    B=A*A+1
    digits=[]
    f=M
    d=[]
    w=[]
    while f:
        f,a=divmod(f,B)
        q,p=divmod(a,A)
        digits.extend((p,q))
        b=B**(len(w)//2)
        w.extend((b,A*b))
        d.extend((q+A*f,f))
    if digits[-1]==0:
        w.pop(); d.pop(); digits.pop()
    d[-1]=1
    r=len(w)
    assert min(d)>=1 and max(w)<=M
    assert dot(w,digits)==M
    assert dot(d,d)<M*M+1
    assert all(u<=4*A*v for u,v in zip([M]+d,d))
    # sparse rows and a direct reverse substitution test
    C=[]
    for i in range(r-1):
        row={i:A,i+1:-1}
        if i%2:
            row[i-1]=1
        assert sum(a*w[j] for j,a in row.items())==0
        C.append(row)
    C.append({j:a for j,a in enumerate(digits)})
    def transpose(x):
        y=[0]*r
        for xi,row in zip(x,C):
            for j,a in row.items():
                y[j]+=xi*a
        return y
    assert transpose(d)==[M]+[0]*(r-1)
    x=[rng.randrange(-30,31) for _ in w]
    extra=rng.randrange(-M,M)
    y=transpose(x)
    y[0]+=extra
    out=[0]*r
    out[-1]=x[-1]
    for j in range(r-1,0,-1):
        out[j-1]=sum(out[i]*C[i].get(j,0) for i in range(j,r))-y[j]
    assert out==x and y[0]-transpose(out)[0]==extra
    return int(r%2)


def matrices():
    cases=[(a,m) for a in range(2,14,2) for m in range(a*a+1,a*a+1001)]
    for a in [2,4,12,26,40]:
        B=a*a+1
        cases.extend((a,B**i+k) for i in range(2,15) for k in (-1,0,1))
        cases.extend((a,rng.randrange(B,B**9)) for _ in range(200))
    odd=sum(matrix_check(a,m) for a,m in cases)
    assert odd and odd<len(cases)
    print("alternating matrix checks:",len(cases),"odd lengths:",odd)


def damping():
    # Test the exact relative polynomial on rational x in [1/2,1].
    ncases=0
    for P in [1,2,3,8,16]:
        t=32*P
        R=130*P
        assert F(2,3)**(R+1)*4**t <= F(1,2)**P
        for b in range(8,17):
            x=F(b,16)
            term=F(1)
            val=term
            for j in range(1,R+1):
                term*=F(t+j-1,j)*(1-x)
                val+=term
            assert 0<=1-x**t*val<=F(1,2)**P
            ncases+=1
    for _ in range(4000):
        u,v,g=[F(rng.randrange(-100,101),rng.randrange(1,13)) for _ in range(3)]
        if g==0: g=F(1)
        assert 2*u*v+(g*u)**2+(v/g)**2==(g*u+v/g)**2
    print("negative-binomial bounds:",ncases,"completion-of-square identities: 4000")


if __name__=="__main__":
    budgets()
    matrices()
    damping()

