"""Fixed, small algebra examples for the accompanying review. No search over secrets.
All field sizes here are 19 and 29. Uses only Python's standard library.
"""
from functools import lru_cache
from itertools import product
from finite_models import ToyCurve


def vec(a,u,b=0,v=(0,0,0,0)):
    return tuple(a*x+b*y for x,y in zip(u,v))


def exercise(p,a,b,P,z,v0,u,degree):
    assert (p,a,b) in ((19,0,2), (29,2,0))
    E=ToyCurve(p,a,b)
    t=p-len(E.points)
    assert (t==2*u+v0 if a==0 else t==2*u)
    assert (u-v0*z)%p==0
    Q=E.add(P,P)
    def aut(R):
        x,y=R
        return ((x*z)%p,y) if a==0 else (-x%p,z*y%p)
    def beta(R):
        S=aut(R)
        return S if degree==1 else E.add(R,E.add(S,S))
    lam=z if degree==1 else (1+2*z)%p
    # The kernel polynomials for 1+2*omega and 1+2*i.
    if degree==1:
        h=[1]
    elif degree==3:
        h=[0,1]
    else:
        assert degree==5
        h=[-a*z*pow(2-z,-1,p)%p,0,1]
    def psi(R):
        return lam*sum(c*pow(R[0],j,p) for j,c in enumerate(h))%p
    assert all((psi(R)==0) == (beta(R) is None) for R in E.points)
    A,B=(u-1,-v0) if degree==1 else (2*(u-1)+v0,-v0)
    assert (A+B*lam)%p==(-1 if degree==1 else -2)%p
    base=[P,Q]
    kr=[]
    for j,R in enumerate((P,Q)):
        T=beta(R)
        # Deliberately translate the first image even when unnecessary.
        if j==0:
            T=E.add(T,P)
        c=1-j
        while T is None or T[0] in {S[0] for S in base}:
            T=E.add(T,P)
            c+=1
            assert c<=12
        base.append(T)
        kr.append(c)
    base=tuple(base)
    assert len({X[0] for X in base})==4 and all(X[1] for X in base)
    e=(1,0,0,0)
    t1,t2=(-kr[0],0,1,0),(-kr[1],0,0,1)
    @lru_cache(None)
    def W(v):
        if max(map(abs,v))<=5:
            return E.W(base,v)
        r=tuple(i%2 for i in v)
        if not W(r):
            r=vec(1,r,2,e)
        assert W(r)
        c=tuple((i+j)//2 for i,j in zip(v,r))
        d=vec(1,c,-1,r)
        return (W(vec(1,c,1,e))*W(vec(1,c,-1,e))*W(d)**2-
                W(vec(1,d,1,e))*W(vec(1,d,-1,e))*W(c)**2)*pow(W(r),-1,p)%p
    # Compare true recursive calls to unshortened confluent determinants.
    probes=[(i,m,-1,1) for i in (-8,-6,6,9) for m in (-2,0,2)]
    for v in probes:
        assert W(v)==E.W(base,v)
    def X(v):
        return (P[0]*W(v)**2-W(vec(1,v,1,e))*W(vec(1,v,-1,e)))%p
    def three(w):
        s,t=X(w),W(w)
        return (3*s**4+6*a*s*s*t**4+12*b*s*t**6-a*a*t**8)%p
    def small_power(n,w):
        assert abs(n) in (1,3,9)
        val=1 if n>0 else -1
        if abs(n)>1:val*=three(w)
        if abs(n)==9:val*=three(vec(3,w))
        assert (W(w)*val-W(vec(n,w)))%p==0
        return val%p
    def split(n): # signed sum of powers of 3, used only on the fixed toy data
        return [(1 if n>0 else -1)*k for k in (9,3,1) for _ in range(abs(n)//k%3)]
    assert sum(split(A))==A and sum(split(B))==B
    checks=hits=early=0
    for i,j in list(product(range(-3,4),repeat=2))+[(13,0),(-13,0),(15,-1),(p*13,0)]:
        s=(i,j,0,0)
        w=vec(i,t1,j,t2)
        av=(i*i-i*j,j*j-i*j,i*j)
        U=1
        for pos,R,m in zip((t1,t2,vec(1,t1,1,t2)),(P,Q,E.add(P,Q)),av):
            U=U*pow(W(pos)*pow(psi(R),-1,p),m,p)%p
        c=lam*sum(t*pow(X(s),k,p)*pow(W(s),degree-1-2*k,p)
                  for k,t in enumerate(h))%p
        corr=U*c%p
        assert W(w)==W(s)*corr%p
        # Add a cancelling pair to force a genuine 9=3*3 composition.
        steps=[(9,s,1),(-9,s,1)]+[(n,s,1) for n in split(A)]+[(n,w,corr) for n in split(B)]
        path=[(0,0,0,0)]
        for n,a0,_ in steps:
            path.append(vec(1,path[-1],n,a0))
        assert path[-1]==vec(A,s,B,w)
        sq=[W(vec(1,t,1,e))**2%p for t in path]
        val=0
        for k,(n,vs,coeff) in enumerate(steps):
            z0=vec(1,path[k],1,path[k+1])
            term=coeff*small_power(n,vs)*W(vec(1,z0,2,e))
            for l,a0 in enumerate(sq):
                if l!=k and l!=k+1:term=term*a0%p
            val=(val+term)%p
        # P has order 13 and Q is the prescribed point 2P.
        R=None
        for _ in range(13):R=E.add(R,P)
        assert R is None and P is not None
        hit=(i+2*j)%13==0
        assert (W(s)==0)==hit and bool(val)==hit
        if not i and not j:assert val==(A+B*lam)*2*P[1]%p
        checks+=1
        hits+=int(hit)
        early+=int(0 in sq[1:-1])
    assert hits and early
    print('p',p,'degree',degree,'shifts',kr,'gates',checks,'hits',hits,
          'vanishing interior factors',early,'determinant comparisons',len(probes))


if __name__=='__main__':
    for degree in (1,3):
        exercise(19,0,2,(4,3),7,3,2,degree)
    for degree in (1,5):
        exercise(29,2,0,(6,5),12,5,2,degree)
