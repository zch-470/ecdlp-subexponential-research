"""Independent exact rational test of the dual ellipsoid reverse search."""
from itertools import product
from math import isqrt
from fractions import Fraction as F

def q(A,x):
    return sum(a*u*v for row,u in zip(A,x) for a,v in zip(row,x))

def qsum(x,v,sgn=1):
    return tuple(a+sgn*b for a,b in zip(x,v))

def directions(A, bound):
    # The fixtures prove Q(x)>=|x|^2. Every parity class has a 0/1
    # representative of norm^2<=bound. This enumeration is test-only.
    d=len(A)
    par={}
    for x in product(range(-isqrt(bound),1+isqrt(bound)),repeat=d):
        y=tuple(t%2 for t in x)
        if any(y) and (y not in par or q(A,x)<q(A,par[y])):
            par[y]=x
    assert len(par)==(1<<d)-1
    return sorted({tuple(s*k for k in v) for s in (-1,1) for v in par.values()})

def scan(A,Vs,R):
    # No recursion. Upon ascent the outgoing child number is the
    # index of the vector just subtracted.
    def parent(x):
        val=q(A,x)
        for j,v in enumerate(Vs):
            if q(A,qsum(x,v,-1))<val:
                return j
        return None
    root=(0,)*len(A)
    x=root
    j=0
    yield x
    while True:
        if j==len(Vs):
            if x==root:
                return
            j=parent(x)
            assert j is not None
            x=qsum(x,Vs[j],-1)
            j+=1
        else:
            u=qsum(x,Vs[j])
            if q(A,u)<=R and parent(u)==j:
                x=u
                j=0
                yield u
            else:
                j+=1

def fixtures():
    tests=count=0
    for v in [(0,0),(1,-1),(1,2),(1,-1,2),(1,-1,0,1)]:
        m=len(v)
        # D=2I+v v^t. Radius may be nonintegral.
        A=[[2*(i==j)+v[i]*v[j] for j in range(m)] for i in range(m)]
        B=max(q(A,x) for x in product(range(2),repeat=m))
        Vs=directions(A,B)
        for R in [0,1,2,3,F(11,2),8,11,16]:
            b=isqrt(int(R)//2)
            D={x for x in product(range(-b,b+1),repeat=m) if q(A,x)<=R}
            S=list(scan(A,Vs,R))
            assert len(S)==len(D) and D==set(S)
            assert 0 in {q(A,x) for x in S}
            tests+=1
            count+=len(D)
    print("dual reverse traversal",tests,"points",count)
    assert count>200

if __name__=="__main__":
    assert __debug__
    fixtures()
    print("PASS")
