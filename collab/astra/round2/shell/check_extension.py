"""Exact tests of springer.md Section 6, importing the sibling check_springer.py."""

from collections import Counter
from itertools import product
from math import isqrt
from check_springer import add, mul, scale, divrem, pn, descend, unit, Done, clean


def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))


def three(p):
    for a,b in product(range(isqrt(p)+1),repeat=2):
        c2=p-a*a-b*b
        if c2>=0 and isqrt(c2)**2==c2:
            return a,b,isqrt(c2)
    raise AssertionError(p)


class Shrink(Exception):
    pass


class Algebra:
    def __init__(self,m,f):
        assert m%2 and f[-1]==1
        self.m,self.f=m,f

    def add(self,x,y):
        return add(x,y,self.m)

    def sub(self,x,y):
        return add(x,y,self.m,-1)

    def mul(self,x,y):
        return divrem(mul(x,y,self.m),self.f,self.m)[1]

    def scalar(self,x,k):
        return scale(x,k,self.m)

    def reduce(self,x):
        return divrem(x,self.f,self.m)[1]

    def power(self,x,t):
        y=[1]
        while t:
            if t%2:
                y=self.mul(x,y)
            t//=2
            x=self.mul(x,x)
        return y

    def val(self,p,x):
        y=[]
        for c in reversed(p):
            y=self.add(self.mul(y,x),clean([c]))
        return y

    def norm(self,v):
        n=[]
        for x in v:
            n=self.add(n,self.mul(x,x))
        return n

    def inv_or_cut(self,b):
        assert b
        m=self.m
        p,q=self.f,b
        u,v=[],[1]
        while q:
            i=pow(unit(q[-1],m),-1,m)
            q,v=scale(q,i,m),scale(v,i,m)
            a,r=divrem(p,q,m)
            p,q=q,r
            u,v=v,self.sub(u,self.mul(v,a))
        if p==[1]:
            assert self.mul(u,b)==[1]
            return u
        other,r=divrem(self.f,p,m)
        assert not r and 1<len(p)<len(self.f)
        f=p if len(p)%2==0 else other
        assert len(f)%2==0 and 1<len(f)<len(self.f)
        raise Shrink(f)

    def cd(self,v,w):
        assert len(v)==len(w)
        if len(v)==1:
            return [self.mul(v[0],w[0])]
        def conj(a):
            return [a[0]]+[self.scalar(x,-1) for x in a[1:]]
        h=len(v)//2
        a,b=v[:h],v[h:]
        c,d=w[:h],w[h:]
        left=[self.sub(x,y) for x,y in zip(self.cd(a,c),self.cd(conj(d),b))]
        right=[self.add(x,y) for x,y in zip(self.cd(d,a),self.cd(b,conj(c)))]
        out=left+right
        assert self.norm(out)==self.mul(self.norm(v),self.norm(w))
        return out


def aux_cert(A,s,u):
    assert A.val([1]*s,u)==[]
    b=next(b for b in range(3,2000,8) if prime(b) and b%s==s-1)
    qr={j*j%b for j in range(1,b)}
    coef=[[1]]+[[] for _ in range(b-1)]
    for a in sorted(qr):
        coef=[A.sub(A.mul(u,x),coef[(j-a)%b]) for j,x in enumerate(coef)]
    plus=coef[1]
    minus=next(coef[j] for j in range(1,b) if j not in qr)
    assert all(coef[j]==(plus if j in qr else minus) for j in range(1,b))
    U=A.sub(A.scalar(coef[0],2),A.add(plus,minus))
    V=A.sub(plus,minus)
    w=A.scalar(A.power(u,(s+1)//2),pow(2,-1,A.m))
    v=[A.mul(w,U)]+[A.scalar(A.mul(w,V),j) for j in three(b)]
    assert A.norm(v)==[A.m-1]
    return [[1]]+v


def value(A,ell,x):
    f=[1]*ell
    ring=Algebra(A.m,f)
    c=aux_cert(ring,ell,[0,1])
    steps=0
    out=[[1]]+[[] for _ in range(7)]
    while len(f)>1:
        e=max(map(len,c))-1
        lead=[clean([v[e]]) if len(v)>e else [] for v in c]
        a=A.norm(lead)
        if not a:
            raise Done("base-negative",lead)
        unit(a[0],A.m)
        q,r=divrem(pn(c,A.m),f,A.m)
        assert not r
        g=scale(q,pow(a[0],-1,A.m),A.m)
        v=[A.val(p,x) for p in c]
        if not A.val(f,x) or not A.val(g,x):
            assert not A.norm(v) and v[0]==[1]
            raise Done("extension-zero",v)
        for i,w in enumerate((v,lead)):
            if (i+steps)%2:
                inv=A.inv_or_cut(A.norm(w))
                w=[A.mul(t,inv) for t in w]
            else:
                A.inv_or_cut(A.norm(w))
            out=A.cd(out,w+[[] for _ in range(3)])
        c=[divrem(v,g,A.m)[1] for v in c]
        f=g
        steps+=1
    assert A.norm(out)==A.val([1]*ell,x)
    return out


def cubic_factor(p):
    return next(f for co in product(range(p),repeat=3)
                if not divrem([1]*7,(f:=[*co,1]),p)[1])


def tests():
    f1,f2=cubic_factor(11),cubic_factor(23)
    fc=[(a+11*((b-a)*pow(11,-1,23)%23))%253 for a,b in zip(f1,f2)]
    counts=Counter()
    for m,f in ((11,f1),(23,f2),(253,fc)):
        A=Algebra(m,f)
        u=[0,1]
        assert A.val([1]*7,u)==[]
        assert not any(sum(pow(x,j,m) for j in range(7))%m==0 for x in range(m))
        v=aux_cert(A,7,u)
        kind,_,steps=descend(f,v,m)
        counts["odd-"+kind]+=1
        for ell in (3,5,7):
            for x in ([1],u,A.add([1],u),A.power(u,3),A.power(u,6)):
                try:
                    value(A,ell,x)
                    counts["eight-square"]+=1
                except Done as done:
                    kind,c=done.args
                    if kind=="extension-zero":
                        desc,_,_=descend(f,c,m)
                        assert desc in ("negative","split")
                    if kind=="base-negative":
                        assert not A.norm(c) and any(c)
                    counts[kind]+=1
                except Shrink:
                    raise AssertionError("A field fiber with cubic minimal polynomial cannot shrink")
    assert counts["eight-square"] and counts["extension-zero"]
    print("order seven only in cubic extension",f1,f2,fc,dict(counts))
    cuts=0
    for p in (5,7,9,11,25,35):
        a=[p-1,1]
        b=[1,0,1]
        f=mul(a,b,p)
        for h in (a,b):
            try:
                Algebra(p,f).inv_or_cut(h)
            except Shrink as z:
                assert z.args[0]==a
                cuts+=1
            else:
                raise AssertionError("missing proper odd quotient")
        # Repeated factor: F/(X-1)^2 shares the factor. No CRT assumption.
        try:
            Algebra(p,mul(a,mul(a,a,p),p)).inv_or_cut(mul(a,a,p))
        except Shrink as z:
            assert z.args[0]==a
            cuts+=1
    print("odd quotients after gcd",cuts)


if __name__=="__main__":
    assert __debug__
    tests()
    print("PASS")

