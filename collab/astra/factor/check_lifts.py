"""Small-characteristic unramified checks for composition.md.
Run python -B astra/factor/check_lifts.py. Only the adjacent module is needed.
The two test weights per period have common denominator p. They model the
division schedule, not the numerical algorithm for constructing shell weights.
"""
from functools import lru_cache
from itertools import product
from check_composition import Ring,Curve,fixture,net,joint,basis,plane,rows_for,dot,stats


class Lifted(Ring):
    """Lift the exact defining polynomials used by Ring(2), Ring(3)."""
    def __init__(self,p,e=3):
        assert p in (2,3)
        self.p,self.e=p,e
        f=(1,0,1,0,0) if p==2 else (-1,-1,0)
        d=self.d=len(f)
        D=self.D=p**e
        q=p**d
        self.u=D**d
        self.exponent=(q*q-1)*p**(e-1)
        self.const=lambda n:n%D
        @lru_cache(maxsize=70000)
        def digits(x):
            return tuple(x//(D**j)%D for j in range(d))
        def code(xs):
            return sum(a%D*D**i for i,a in enumerate(xs))
        @lru_cache(maxsize=100000)
        def add(x,y):
            return code(a+b for a,b in zip(digits(x),digits(y)))
        @lru_cache(maxsize=70000)
        def neg(x):
            return code(-a for a in digits(x))
        @lru_cache(maxsize=150000)
        def mul(x,y):
            z=[0]*(2*d-1)
            for i,a in enumerate(digits(x)):
                if a:
                    for j,b in enumerate(digits(y)):
                        z[i+j]+=a*b
            for k in range(2*d-2,d-1,-1):
                for j,c in enumerate(f):
                    z[k-d+j]-=c*z[k]
            return code(z[:d])
        @lru_cache(maxsize=70000)
        def inv(x):
            z=1
            u=x
            k=(q-1)*p**(e-1)-1
            while k:
                if k&1: z=mul(z,u)
                k//=2
                u=mul(u,u)
            assert mul(x,z)==1
            return z
        self.A,self.N,self.T,self.I=add,neg,mul,inv

    def lift(self,x):
        return sum((x//self.p**i%self.p)*self.D**i for i in range(2*self.d))

    def digit(self,x,h=0):
        return sum((x//self.D**i//self.p**h%self.p)*self.p**i for i in range(2*self.d))

    def residue(self,x):
        return self.digit(x)

    def divide_p(self,x):
        assert self.digit(x)==0
        return sum((x//self.D**i%self.D//self.p)*self.D**i for i in range(2*self.d))


def hensel(C0,C,P,n,order=None):
    F0,F=C0.F,C.F
    x,y=map(F.lift,P)
    def system(x,y):
        curve=F.sub(F.mul(y,F.add(y,F.mul(C.a1,x))),C.rhs(x))
        return curve,C.rankone((x,y))(n)
    for h in range(1,F.e):
        v=system(x,y)
        step=F.p**h
        def diff(w):
            return tuple(F.digit(F.sub(a,b),h) for a,b in zip(w,v))
        a,c=diff(system(F.add(x,step),y))
        b,d=diff(system(x,F.add(y,step)))
        T,S=F0.mul,F0.sub
        det=S(T(a,d),T(b,c))
        assert det
        u,w=(F.digit(z,h) for z in v)
        dx=F0.div(S(T(b,w),T(d,u)),det)
        dy=F0.div(S(T(c,u),T(a,w)),det)
        x=F.add(x,F.mul(step,F.lift(dx)))
        y=F.add(y,F.mul(step,F.lift(dy)))
        stats["unit_jacobian"]+=1
    assert system(x,y)==(0,0)
    assert tuple(map(F.residue,(x,y)))==P
    assert C.orbit((x,y),order or n)
    return x,y


def run(p,m,r=5,M=25,x=2):
    C0,g,h=fixture(p,r,m)
    F=Lifted(p)
    C=Curve(F,F.lift(C0.a6))
    G,H=hensel(C0,C,g,r*m),hensel(C0,C,h,m)
    assert C.mul(G,m)==hensel(C0,C,C0.mul(g,m),M,r)
    assert C.mul(G,m*x)==hensel(C0,C,C0.mul(g,m*x),M,r)
    changed=net(C,G,H,r*m,m)
    b=basis(M)
    c=M//r
    u,v=plane(b,x,r)
    rows=rows_for(r,u,v)
    H0,_,*hm=joint(C,changed,r,m,M,x,b)
    Hr,direct,*hr=joint(C,changed,r,m,r,x,b,c)
    assert all(F.unitpower(a,c)==b for a,b in zip(hr[:3],hm[:3]))
    assert hr[3:]==hm[3:]

    def weight(index,first,second):
        a=F.const(1+index*p)
        return F.add(F.mul(a,first),F.mul(F.sub(p,a),second))

    hits=0
    # Include a vanishing and a nonvanishing four-dimensional probe.
    test=[(0,0,0,0),next(z for z in product(range(m),repeat=4)
                          if all(dot(w,z)%m for w in rows))]
    for z in test:
        C4=tuple(t for i in z for t in (4*i,0))
        truth=0
        numer=0
        weighted=[]
        for k in range(r):
            line=0
            for j in range(r):
                W=tuple((a*2*j+d*4*k)%r for a,d in zip(u,v))
                ref=direct(C4,W)
                assert ref==Hr(C4,2*j,4*k)
                first=H0(C4,2*j,4*k)
                second=H0(C4,2*(j+M),4*(k-M))
                assert first==second==ref
                stats["lifted_joint"]+=1
                truth=F.add(truth,ref)
                line=F.add(line,weight(j,first,second))
            line=F.mul(F.const(c),line)
            numer=F.add(numer,line)
            stage1=F.divide_p(line)
            # Choose a genuinely different representative of the same
            # inner answer modulo p^2 in the second copy.
            other=F.add(stage1,F.mul(p*p,F.lift((k+1)%F0size(p))))
            weighted.append(weight(k,stage1,other))
        truth=F.mul(F.const(c*c),truth)
        numer=F.mul(F.const(p*c),numer)
        assert numer==F.mul(p*p,truth)
        answer=F.residue(F.divide_p(F.mul(F.const(c),F.sum(weighted))))
        assert answer==F.residue(truth)
        assert (truth==0)==(answer==0)==any(dot(w,z)%m==0 for w in rows)
        if answer:
            assert F.digit(numer,0)==F.digit(numer,1)==0
            assert F.digit(numer,2)==answer
            hits+=1
    assert hits==1
    print(f"PASS p={p}, unramified degree={2*F.d}, lift=p^3, "
          f"M={M}, r={r}, m={m}, complete recombination checked",flush=True)


def F0size(p):
    return 2**10 if p==2 else 3**6


if __name__=="__main__":
    assert __debug__
    run(2,3)
    run(3,7,x=3)
    print(dict(stats))
