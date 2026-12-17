"""Toy long Weierstrass examples in characteristics two and three."""
from flint import fq_default_ctx
from functools import lru_cache
from math import gcd,isqrt


class ToyCurve:
    def __init__(self,p,m,ids):
        assert p in (2,3) and p**m<=729
        self.p,self.m,self.q=p,m,p**m
        F=self.F=fq_default_ctx(p,m,'t')
        self.elements=[F([(i//p**j)%p for j in range(m)]) for i in range(p**m)]
        self.ids=tuple(ids)
        self.a=tuple(self.elements[i] for i in ids)
        a1,a2,a3,a4,a6=self.a
        b2=a1*a1+4*a2
        b4=a1*a3+2*a4
        b6=a3*a3+4*a6
        b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
        self.b=b2,b4,b6,b8
        assert -b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6!=0
    def idx(self,z):
        return sum(int(d)*self.p**i for i,d in enumerate(z.to_list()))
    def pointid(self,P):
        if P is None:return None
        return tuple(self.idx(z) for z in P)
    def test(self,P):
        if P is None:return True
        a1,a2,a3,a4,a6=self.a
        x,y=P
        return y*y+a1*x*y+a3*y==x**3+a2*x*x+a4*x+a6
    def points(self):
        a1,a2,a3,a4,a6=self.a
        for x in self.elements:
            rhs=x**3+a2*x*x+a4*x+a6
            c=a1*x+a3
            if self.p==3:
                assert c==0
                if rhs.is_square():
                    y=rhs.sqrt()
                    yield x,y
                    if y!=0:yield x,-y
            else:
                for y in self.elements:
                    if y*y+c*y==rhs:yield x,y
    def neg(self,P):
        if P is None:return None
        a1,a2,a3,a4,a6=self.a
        x,y=P
        return x,-y-a1*x-a3
    def slope(self,P,Q):
        a1,a2,a3,a4,a6=self.a
        (x,y),(z,w)=P,Q
        if x==z:
            assert y==w
            return (3*x*x+2*a2*x+a4-a1*y)/(2*y+a1*x+a3)
        return (y-w)/(x-z)
    def add(self,P,Q):
        if P is None:return Q
        if Q is None:return P
        a1,a2,a3,a4,a6=self.a
        if P==self.neg(Q):return None
        slope=self.slope(P,Q)
        (x,y),(z,w)=P,Q
        t=slope**2+a1*slope-a2-x-z
        h=slope*(x-t)-y-a1*t-a3
        return t,h
    def mul(self,j,P):
        if j<0:return self.mul(-j,self.neg(P))
        Q=None
        while j:
            if j&1:Q=self.add(P,Q)
            P=self.add(P,P)
            j//=2
        return Q
    def order(self,P):
        Q=P
        for r in range(1,2*self.q+8):
            if Q is None:return r
            Q=self.add(Q,P)
        raise ValueError
    def scalar_order(self,z):
        a=z
        for r in range(1,self.q):
            if a==1:return r
            a=a*z
        raise ValueError
    def net(self,P):
        assert self.test(P)
        x,y=P
        a1,a2,a3,a4,a6=self.a
        b2,b4,b6,b8=self.b
        v=2*y+a1*x+a3
        assert v!=0
        @lru_cache(None)
        def W(n):
            if n<0:return -W(-n)
            if n<=1:return self.F(n)
            if n==2:return v
            if n==3:return 3*x**4+b2*x**3+3*b4*x**2+3*b6*x+b8
            if n==4:
                return v*(2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x
                          +(b2*b8-b4*b6)*x+b4*b8-b6**2)
            k=n//2
            if n%2:return W(k+2)*W(k)**3-W(k-1)*W(k+1)**3
            return W(k)/v*(W(k+2)*W(k-1)**2-W(k-2)*W(k+1)**2)
        return W
    def period(self,m,W):
        assert W(m)==0
        rho=W(m+1)**2*W(2)/W(m+2)
        chi=W(m+1)/rho
        nu=rho*chi**(-((m-1)//2)) if m%2 else None
        return rho,chi,nu
    def params(self,P,M,mu):
        r=self.order(P)
        assert 1<r<=M and M%r==0 and M%2 and M%self.p
        W=self.net(P)
        rho,chi,nu=self.period(M,W)
        assert mu**M==nu
        b=self.period(r,W)[2]/mu**r
        D=self.scalar_order(b)
        R=r*D
        assert M%R==0
        e=M//R
        rp=r//gcd(e,r)
        if M%(r*r)==0:assert D%rp==0
        return r,b,D,R,e,rp,R//rp

