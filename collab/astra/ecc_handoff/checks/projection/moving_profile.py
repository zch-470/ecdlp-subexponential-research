"""Exact piecewise-polynomial integrals for moving intervals in a cyclic group."""
from fractions import Fraction as F
from math import sqrt
from functools import lru_cache

O, I = F(0), F(1)
H = F(7, 5)


def clip(x):
    return max(O, min(I, x))


def controls(t, mode, h=H):
    if mode == "balanced":
        d=O
        e=max(O,min(t,5*h/12-t/4,7*h/8-t))
    elif mode == "asymmetric":
        d=min(max(O,F(3,5)-t),t)
        e=max(O,F(21,40)-abs(t-F(13,20)))
    else:
        raise ValueError(mode)
    return d,e


def stages(mode,h=H):
    if mode=="balanced":
        return [O,h/3,11*h/18,7*h/8,h+1]
    return [O,F(1,8),F(3,10),F(3,5),F(13,20),F(47,40),h+1]


def segments(t,mode,h):
    d,e=controls(t,mode,h)
    half=[O,h,e,h-e,d,t,t-1]
    for width in [t+d,t-d] if mode=='asymmetric' else [t]:
        for x in (width,width-1):
            for s in (-1,1):
                half.append(h-e+s*x)
                half.append(e+s*(h-x))
    return half


def crossings(mode,h):
    pts=set(stages(mode,h))
    initial=sorted(pts)
    for l,r in zip(initial,initial[1:]):
        left=segments(l,mode,h)
        right=segments(r,mode,h)
        for i in range(len(left)):
            for j in range(i):
                a,b=left[i]-left[j],right[i]-right[j]
                if a*b >= 0:
                    continue
                w=a/(a-b)
                x=left[i]+w*(right[i]-left[i])
                if 0<=x<=h:
                    pts.add(l+w*(r-l))
    return sorted(pts)


@lru_cache(None)
def coverage_cost(t,mode,h):
    points=sorted({x for x in segments(t,mode,h) if 0<=x<=h})
    d,e=controls(t,mode,h)
    def value(x):
        f=abs(x-h+e)
        g=h-abs(x-e)
        def signed(a,b):
            return (1-clip(a-f)/2)*(1-clip(b-g)/2)
        z=signed(t+d,t-d)
        if d:
            z=(z+signed(t-d,t+d))/2
        return z*(1-clip(t-max(d,x)))
    return sum((r-l)*(value(l)+4*value((l+r)/2)+value(r))/6
               for l,r in zip(points,points[1:]))/h


def integral(mode,h=H):
    pts=crossings(mode,h)
    ans=O
    for l,r in zip(pts,pts[1:]):
        z=[coverage_cost(l+(r-l)*j/4,mode,h) for j in range(5)]
        ans+=(r-l)*sum(c*d for c,d in zip((7,32,12,32,7),z))/90
    return ans


def main():
    for mode in ("asymmetric","balanced"):
        total=integral(mode)
        print(mode, "knots", len(crossings(mode,H)), "integral",total,"value",float(total)*sqrt(2/H))
        print(*crossings(mode,H))
    assert integral("asymmetric") == F(275229585259,309657600000)
    total = integral("balanced")
    assert total == F(4178940032513,4702924800000)
    u=2**126
    q=2**125
    L=500000
    assert F(9,2)*F(3*L,2)*F(1,10**12)+F(3,2*L)+F(28,u*u)<F(7,10**6)
    ratio = F(1000011,10**6)
    assert (1+F(1,q*q-1))/(1-F(1,10**5)) < ratio
    rest=3*F(7,10**6)+F(1,10**12)+F(4,u)
    assert (F(10621,10**4)-rest)**2 > ratio**2*F(10,7)*total**2
    print("looser cross-check with a different smoothing distribution",float(ratio)*sqrt(10/7)*float(total)+float(rest))
    for h in [F(7,5),F(24,17),F(17,12),F(10,7)]:
        k=integral("balanced",h)
        print('balanced',h,k,float(k)*sqrt(2/h))


if __name__=="__main__":
    main()
