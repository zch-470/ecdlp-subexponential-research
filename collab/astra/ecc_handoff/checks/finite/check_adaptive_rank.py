"""Exact rational certificate for two score tables indexed by the random key."""
from fractions import Fraction as F


def log_interval(x):
    assert x>=1
    t=(x-1)/(x+1)
    n=128
    lo=2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
    return lo,lo+2*t**(2*n+1)/((2*n+1)*(1-t*t))


def check():
    rows=[
        ('10.241 23.676 28.996 30.350 30.655','3.633 15.558 25.897 29.674 30.708'),
        ('3.024 5.980 7.156 7.437','1.626 4.298 6.585 7.456'),
        ('3.008 5.881 6.921','1.658 4.417 6.929'),
        ('2.987 5.340','1.701 5.333'),
        ('2.687','2.687'),
    ]
    k=len(rows)
    d=[F(7)]+[F('1.55')]*(k-1)+[F(1)]
    L,D,l=F('2.7465'),F('1.089'),F('.6932')
    u=[];v=[]
    penalty=0
    for j,two in enumerate(rows):
        t=[[F(1)]+list(map(F,row.split())) for row in two]
        assert all(len(a)==k+1-j for a in t)
        uu=[];vv=[]
        for p in range(1,k+1-j):
            w=F(2,3)**p/p
            weights=[w,F(1,p)-w]
            uu.append(sum(z*log_interval(a[p]/a[p-1])[0] for z,a in zip(weights,t)))
            vv.append(sum(z*(a[p]-a[p-1])/d[j] for z,a in zip(weights,t)))
        u.append(uu)
        v.append(vv)
        penalty+=(max(a[-1] for a in t)-1)/d[j]
    for j in range(k-1):
        for p,val in enumerate(u[j+1]):
            assert v[j][p+1]<=val
    for j,x in enumerate(d):
        assert log_interval(x)[1]-1+1/x+(v[j-1][0] if j else 0)<=D
    assert sum(u[0])>L and log_interval(F(2))[1]<l
    U=2**126
    error=(D*(k+1)*(2+F(1,U))+penalty*F(2*U,U-2))/L
    assert error<17
    for eta,s,value in [(F(2,3),F(1,512),F('1.25367')),
                        (F('.671'),0,F('1.25333'))]:
        C=(D+l*eta)/L
        assert C>F(1,2)
        assert F(8,9)/C>(value+l*s/(L*C)+F(38,U))**2
        assert value**2>F(355,226)
    print('key tables passed; L lower and error upper:',float(sum(u[0])),float(error))


if __name__=='__main__':
    check()

