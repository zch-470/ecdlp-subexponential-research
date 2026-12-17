"""Exact continuous-profile comparison for adding a second integer representative."""
from fractions import Fraction as F
from functools import lru_cache
from math import sqrt
from moving_profile import clip, integral


def control(t,h,post=None):
    e=max(F(0),min(t,5*h/12-t/4,7*h/8-t))
    if post is not None:
        e=max(e,t-h*post)
    return e


def knots(t,h,post,all_lifts):
    e=control(t,h,post)
    values=[F(0),h,e,h-e,t,t-1,2*h-t,2*h-t+1]
    for w in (t,t-1):
        for s in (-1,1):
            values.append(h-e+s*w)
            values.append(e+s*(h-w))
            if all_lifts:
                values.append(h-e+s*(2*h-w))
                values.append(e+s*(w-h))
    return values


def breaks(h,post=None,all_lifts=False):
    pts={F(0),h/3,11*h/18,7*h/8,h,h+1}
    if post is not None:
        assert 1 <= post <= 1+1/h
        pts.add(h*post)
    initial=sorted(pts)
    for l,r in zip(initial,initial[1:]):
        u,v=knots(l,h,post,all_lifts),knots(r,h,post,all_lifts)
        for i in range(len(u)):
            for j in range(i):
                x,y=u[i]-u[j],v[i]-v[j]
                if x*y>=0:continue
                w=x/(x-y)
                if 0<=u[i]+w*(v[i]-u[i])<=h:
                    pts.add(l+w*(r-l))
    return sorted(pts)


def boole(f,l,r,refine=False):
    if refine:
        # Seven-node closed Newton-Cotes quadrature, exact to degree 7.
        weights=[41,216,27,272,27,216,41]
    else:
        weights=[7,32,12,32,7]
    n=len(weights)-1
    return (r-l)*sum(c*f(l+(r-l)*j/n) for j,c in enumerate(weights))/sum(weights)


@lru_cache(None)
def value(t,h,post,all_lifts):
    e=control(t,h,post)
    pts=sorted({k for k in knots(t,h,post,all_lifts) if 0<=k<=h})
    def weight(z):
        y=1-clip(t-z)/2
        return y*(1-clip(t-2*h+z)/2) if all_lifts else y
    def f(s):
        return weight(abs(s-h+e))*weight(h-abs(s-e))*(1-clip(t-s))*(1-clip(t-2*h+s))
    return sum(boole(f,l,r,all_lifts) for l,r in zip(pts,pts[1:]))/h


def direct(h,post=None,all_lifts=False):
    pts=breaks(h,post,all_lifts)
    return sum(boole(lambda t:value(t,h,post,all_lifts),l,r,all_lifts)
               for l,r in zip(pts,pts[1:]))


def main():
    for h in (F(7,5),F(27,20),F(19,14)):
        old=integral("balanced",h)
        closed=old-1/(192*h)
        assert direct(h)==closed
        if h==F(27,20):
            assert direct(h,None,True)==closed
        print(h,"one lift",old,"mixed second",closed,"coefficient",float(closed)*sqrt(2/h))
    h=F(27,20)
    j2=integral("balanced",h)-1/(192*h)
    assert j2==F(16603882427591,19110297600000)
    for budget,target in ((F(23,10**6),F(10576,10000)),(F(156,10**6),F(1058,1000))):
        assert (target-3*budget-F(1,10**12)-F(150,2**126))**2 > F(1000006,10**6)**2 * F(40,27) * j2**2
if __name__=="__main__":
    main()
