"""Tiny integer sumsets, alias identities and explicit analytic inequalities."""
from fractions import Fraction as F
from math import factorial
from cmath import exp as cexp, pi


def sidon(q):
    v=q*q-1
    def dfs(a,R):
        if len(a)==q:
            return a
        for x in range(a[-1]+1,v):
            d={(x-y)%v for y in a}|{(y-x)%v for y in a}
            if len(d)!=2*len(a) or d&R or any(y%(q+1)==0 for y in d):
                continue
            out=dfs(a+[x],R|d)
            if out is not None:
                return out
        return None
    ans=dfs([0],set())
    assert ans is not None
    return ans


def check_sumsets(A,N):
    q=len(A)
    v=q*q-1
    def sums(B):
        return {(x+y)%N for x in B for y in B if x<y}
    def diffs(B):
        return {(x-y)%N for x in B for y in B if x!=y}
    def opposite(B):
        return {(x+y)%N for x in B for y in B if x<y and 2*(x-y)%N}
    SA=sums(A)
    DA=diffs(A)
    assert len(SA)==q*(q-1)//2 and len(DA)==q*(q-1)
    x=range(N)
    roots=[cexp(-2j*pi*j/N) for j in x]
    K=[abs(sum(roots[(j*i)%N] for j in range(4)))**2/4 for i in x]
    def transform(a):
        return [sum(b*roots[(i*j)%N] for i,b in enumerate(a))/N for j in x]
    kernel=transform(K)
    alias=0
    cases=0
    for k in range(q+1):
        l=(k+1)//2
        r=q-k//2
        M=A[l:r]
        L=A[:l]
        H=A[r:]
        P={i for i in DA-diffs(M) if 1<=i<v}
        P1={v-i for i in P}
        P2={(-i)%N for i in P1}
        D=DA|P1|P2
        assert len(D)==len(DA)+2*len(P)
        U={i+v for i in SA-sums(A[l:]) if i<v}
        V={i-v for i in SA-sums(A[:r]) if v<=i<2*v}
        S=SA|U|V
        assert len(S)==len(SA)+len(U)+len(V)
        if k==q:
            assert len(D)==2*q*(q-1)
        B=set(A)|{a+v for a in L}|{(a-v)%N for a in H}
        a0=[]
        for c in range(N):
            W=B|{(c-a)%N for a in B}
            Z=S|{(2*c-a)%N for a in S}|{(c-a)%N for a in D}
            assert len(Z-sums(W))<=4*q
            assert len(Z-opposite(W))<=8*q
            a0.append(1-len(Z)/N)
            cases+=1
        fft=transform
        R=fft([int(i not in S) for i in x])
        Bf=fft([int(i not in D) for i in x])
        a1=sum(weight*sum(R[(-i-r)%N]*Bf[(2*i+r)%N]*R[i] for i in x)
               for r,weight in enumerate(kernel) if abs(weight)>1e-10)
        assert abs(a1-sum(c*d for c,d in zip(K,a0))/N)<1e-12
        alias+=1
    return cases,alias


def exp_lo(x,k=18):
    return sum(x**i/factorial(i) for i in range(k+1))


def exp_hi(x,k=18):
    return exp_lo(x,k)+x**(k+1)/factorial(k+1)/(1-x/(k+2))


def check_bounds():
    assert exp_hi(F(69,100))<2<exp_lo(F(7,10))
    assert exp_lo(F(231,100))>10
    assert exp_hi(F(1))<F(2718282,10**6)
    s2=F(141421356,10**8)
    t2=F(141421357,10**8)
    assert s2**2<2<t2**2
    sp=F(12533142,10**7)
    assert sp**2>F(355,226)
    u=2**126
    L=10**7
    tau=F(99999,100000)
    assert tau*u/t2>2**125
    assert F(1255,10)*F(69,100)-F(1,50000)>86
    assert tau*(1+F(1,25*86**2))<1
    delta=F(101,10**7)
    assert (1-tau**2)/2+F(1,u**2)<delta
    spec=16*L*354*714/(2**62*s2)
    assert spec<F(63,10**7)
    mean=(3+7*F(231,100))/(2*L)
    assert mean<F(1,10**6)
    assert spec+7*delta+2*mean+F(5,u*u)+F(8,u)<F(8,10**5)
    poly1=[F(c,48) for c in [11,-44,78,-64,16]]
    poly2=[F(c,8) for c in [1,-2,1]]
    def integral(coefs,x):
        return sum(c*x**(i+1)/(i+1) for i,c in enumerate(coefs))
    assert integral(poly1,F(1,2))+integral(poly2,1)-integral(poly2,F(1,2))==F(13,240)
    assert F(12193,8640)/2+F(13,240)==F(13129,17280)
    A=sum(F((-1)**i,factorial(i)*(2*i+1)) for i in range(12))
    M=F(2718282,10**6)*(sp-s2*A)
    assert M<F(5359,10000)
    assert M+t2/10**5+F(13,2*u)<F(536,1000)
    assert 2*delta+F(10,u)<F(203,10**7)
    total=(F(13129,17280)*t2+F(7,10**5)/s2+F(8,10**5)*t2+
           F(536,1000)*F(203,10**7)+F(5,u))
    assert total<F(10747,10000)
    print('spectral upper',float(spec),'total upper',float(total))


if __name__=='__main__':
    counts=aliases=0
    for q in (3,4,5,7,8,9):
        A=sidon(q)
        v=q*q-1
        for N in (2*v+1,2*v+2,2*v+3):
            cases,alias=check_sumsets(A,N)
            counts+=cases
            aliases+=alias
    print('prefix-translation cases',counts,'odd/even transforms',aliases)
    check_bounds()
