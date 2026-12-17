"""Integer interval lifts and rigorous rational bounds for the saturated profile."""
from fractions import Fraction as F
from math import ceil
from small_checks import sidon,exp_hi,exp_lo


def check_finite():
    root=F(141421356,10**8)
    assert root*root<2
    assert exp_hi(F(69,100))<2<exp_lo(F(7,10))
    u=2**126
    tau=F(99999,100000)
    a0=F(50,133)
    assert tau*tau*a0>F(1,4)
    assert F(125*69,100)>86
    assert tau*(1+F(1,25*86**2))<1
    b0=F(133,100)
    b1=F(1330027,10**6)
    assert b0<1/(2*(tau*tau*a0-F(1,u*u)))<b1
    D=lambda s: -28*s**5-2940*s**4-1880*s**3+10600*s**2+1380*s-1507
    Q=lambda b: -4*b**5-560*b**4+3200*b**3-1120*b**2+13840*b-2227
    assert 21200-F(5640,2)-F(11760,4)-F(140,8)>0
    lo=F(1329972362791,10**12)
    hi=F(1329972362792,10**12)
    assert D(lo-1)<0<D(hi-1) and D(b0-1)>0
    assert F(10649358278,10**10)**2*2*8640**2*hi**3<Q(lo)**2
    assert Q(hi)**2<F(10649358279,10**10)**2*2*8640**2*lo**3
    assert Q(b1)**2<F(1064935829,10**9)**2*2*8640**2*b1**3
    K=10**5
    w1=179*177/(2**62*root)
    assert w1<F(5,10**15)
    rho=177/(2**62*root)
    assert rho<F(3,10**17)
    assert (F(103,100)*2*F(1415,1000)+F(205,100))<5
    z=F(1,K)+F(1,u*u)
    spec=5*w1*K
    shift=27*z*z+12*z/(u*u)
    assert spec<F(25,10**10)
    assert shift<F(28,10**10)
    eps=F(6,10**9)
    assert spec+shift+F(12,u)+F(10,u*u)<eps
    upper=F(1064935829,10**9)+3*eps+6*rho+F(100,u)
    assert upper<F(106493585,10**8)
    print('minimum beta interval',float(lo),float(hi))
    print('spectral / shift / final',float(spec),float(shift),float(upper))


def geometric_test(A,N):
    v=len(A)**2-1
    def S(B):
        return {(a+b)%N for a in B for b in B if a<b}
    def D(B,C):
        return {(a-b)%N for a in B for b in C if (a-b)%v}
    Sv={(a+b)%v for a in A for b in A if a<b}
    Dv={(a-b)%v for a in A for b in A if (a-b)%v}
    sample=set(a+j*v for a in A for j in (-1,0,1))
    checks=0
    labels=0
    misses=0
    for phase in range(N+1):
        # phase=2vt, including integer and half-integer lift endpoints.
        t=F(phase,2*v)
        L=-t*v/2
        R=v+t*v/2
        B={a for a in sample if L<=a<R}
        X={a for a in B if L<=a<L+v}
        Y={a for a in B if R-v<=a<R}
        assert len(X)==len(A)==len(Y)
        assert len(B)==len({a%N for a in B})
        sx,sy=S(X),S(Y)
        dxy,dyx=D(X,Y),D(Y,X)
        ext_s=S(B)
        ext_d=D(B,B)
        mask_s=set()
        mask_d=set()
        for y in range(-(N//2),N-N//2):
            j=y+v
            diff=(y%v in Dv if abs(y)<=t*v else y%N in (dyx if y>0 else dxy))
            if diff:
                mask_d.add(y%N)
            if abs(y)==t*v:
                summ=False
            else:
                summ=(j%v in Sv if abs(y)<t*v else j%N in (sy if y>0 else sx))
            if summ:
                mask_s.add(j%N)
        assert mask_s<=ext_s and mask_d<=ext_d
        if phase==N:
            assert len(mask_d)>=N-N//(len(A)+1)-1
        checks+=1
        labels+=len(mask_s)+len(mask_d)
        misses+=len(ext_s-mask_s)+len(ext_d-mask_d)
    return checks,labels,misses


if __name__=='__main__':
    check_finite()
    tests=[]
    for q in (3,4,5,7,8,9):
        v=q*q-1
        A=sidon(q)
        for N in sorted({2*v,2*v+1,5*v//2,8*v//3,3*v-1,3*v}):
            tests.append(geometric_test(A,N))
    print('time slices, retained incidences, additional covers',
          tuple(sum(row) for row in zip(*tests)))
