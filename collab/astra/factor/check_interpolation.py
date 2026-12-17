"""Small exact stress tests for Kiltz §§6–15. Python 3.10+, no packages.

Genus 1, N=4, t=q^2 in the formal branch check.  Compares an actual
cleared addition recurrence against independently expanded branch Fourier
products, including E<0, H(0)=0 and coincident projection fibers.
A separate finite-ring test uses multiplication traces with non-unit rank.
"""
from collections import Counter
from itertools import product
from math import isqrt,prod
from random import Random

P=1000003
K=64
stats=Counter()


class S:
    """F_P[q]/q^K, sparse coefficients."""
    def __init__(self,d=0):
        if isinstance(d,int): d={0:d}
        self.d={k:v%P for k,v in d.items() if k<K and v%P}
        assert all(k>=0 for k in self.d)
    def __neg__(self):
        return S({k:-v for k,v in self.d.items()})
    def __add__(self,b):
        if isinstance(b,int): b=S(b)
        d=self.d.copy()
        for k,v in b.d.items(): d[k]=d.get(k,0)+v
        return S(d)
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        if isinstance(b,int): return S({i:v*b for i,v in self.d.items()})
        d={}
        for i,x in self.d.items():
            for j,y in b.d.items():
                if i+j<K: d[i+j]=d.get(i+j,0)+x*y
        return S(d)
    __rmul__=__mul__
    def __eq__(self,b): return not (self-b).d
    def __getitem__(self,i): return self.d.get(i,0)
    def val(self): return min(self.d,default=K)
    def shift(self,i):
        assert i>=0
        return S({k+i:v for k,v in self.d.items()})
    def inv(self):
        c=pow(self[0],-1,P)
        d={0:c}
        for i in range(1,K):
            d[i]=-c*sum(v*d[i-j] for j,v in self.d.items() if 0<j<=i)%P
        return S(d)
    def __pow__(self,n):
        if n<0: return self.inv()**(-n)
        z=S(1)
        t=self
        while n:
            if n&1: z=z*t
            t=t*t
            n//=2
        return z


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),S())


def scale(v,c):
    return tuple(x*c for x in v)


def theta(B,V,shift):
    # theta_r(q^(-2B) V) q^(2*shift)
    out=[S() for _ in range(4)]
    for m in range(-20,24):
        e=2*(m*m-B*m+shift)
        assert e>=0
        if e<K:
            out[m%4]+= (V**m).shift(e)
    return out


def level8_constant(s):
    return sum((S(1).shift(m*m) for m in range(-isqrt(K),isqrt(K)+1)
                if m%8==s),S())


A=[level8_constant(i) for i in range(8)]
H0=A[0]**2-A[4]**2
H1=A[1]**2-A[3]**2
H=H0*H1
assert H0.val()==0 and H1.val()==H.val()==2


def psi(X):
    # From theta_a(z) theta_b(z) use two 2x2 inversions per parity.
    # The result represents H*Psi_i(z); no division by H.
    res=[None]*8
    for i,(a,b,c,d) in enumerate(((0,0,2,2),(0,1,2,3),(1,1,3,3),(1,2,0,3))):
        odd=i%2
        f,g,h=(A[1],A[3],H0) if odd else (A[0],A[4],H1)
        U,V=X[a]*X[b],X[c]*X[d]
        res[i]=(f*U-g*V)*h
        res[i+4]=(f*V-g*U)*h
    return res


omega=(2,3,5,7)
l0=(1,3,5,9)
l1=(7,11,19,37)
ell=(13,17,23,31)


def add_clear(X,Y):
    # (1 x omega) H^2 B_add(X^2,Y^2), from the sum/difference identity.
    A,B=psi(X),psi(Y)
    return tuple(sum((omega[j]*(A[(i+j)%8]*B[(i-j)%8]+
                      A[(i+j+4)%8]*B[(i-j+4)%8]) for j in range(4)),S())
                 for i in range(4))


def chart(nu,y):
    # V^-nu q^(2*kappa) Theta has leading pair 1,V at nu,nu+1.
    coeff=[b-y*a for a,b in zip(l0,l1)]
    inv=pow(coeff[(nu+1)%4],-1,P)
    V=S(-inv*coeff[nu])
    assert V[0]
    B=2*nu+1
    k=nu*(nu+1)
    # A fixed point update gains >=4 q-adic digits because the nonlinear
    # remainder vanishes modulo q^4.
    for _ in range((K+3)//4):
        X=scale(theta(B,V,k),V**(-nu))
        V=V-dot(coeff,X)*inv
    X=theta(B,V,k)
    assert dot(coeff,X)==0
    L=dot(omega,X)
    X=scale(X,dot(l0,X).inv())
    assert dot(l0,X)==1 and dot(l1,X)==y
    return nu,V,k,L,X,dot(ell,X)


def fourier(x,y,w):
    n0,V0,k0,L0,_,_=x
    n1,V1,k1,L1,_,_=y
    a,b=w
    s=a+b
    A0,A1,B=2*a*a-a*s,2*b*b-b*s,a*b
    k=(n0+n1+1)**2
    L01=dot(omega,theta(2*(n0+n1+1),V0*V1,k))
    assert L0[0] and L1[0] and L01[0]
    c=L0**(-A0)*L1**(-A1)*L01**(-B)
    T0,T1=2*n0+1,2*n1+1
    U=V0**a*V1**b
    out=[S() for _ in range(4)]
    # Independent direct expansion with q^3 clearing the possible pole.
    for m in range(-20,24):
        E=m*m-m*(T0*a+T1*b)+k0*A0+k1*A1+k*B
        assert 4*E==(2*m-T0*a-T1*b)**2-(a-b)**2
        if E<0: stats["negative_terms"]+=1
        assert 3+2*E>0
        if 3+2*E<K:
            out[m%4]+=(U**m*c).shift(3+2*E)
    return tuple(out)


def cleared(x,y):
    # Use h=1 and both marks. In the (1,1) parity state retain the
    # common H^2 on numerator and denominator. Hence Dhat=H^4 D.
    X,Y=x[4],y[4]
    F0=theta(0,S(1),0)
    U=add_clear(X,Y)
    P0={(0,0):F0,(1,0):X,(0,1):Y,(1,1):U}
    d={v:(S(1) if v==(0,0) else dot(omega,z)) for v,z in P0.items()}
    o={v:dot(omega,z) for v,z in P0.items()}
    D=prod(d[v]*o[v] for v in P0)
    assert D.val()==4
    parity={v:scale(P0[v],o[v]*prod(d[u]*o[u] for u in P0 if u!=v)) for v in P0}
    for w in product(range(3),repeat=2):
        z=tuple(i//2 for i in w)
        zz=tuple((i+1)//2 for i in w)
        eps=tuple(i%2 for i in w)
        scalar=d[eps]**2*prod(d[u]*o[u] for u in P0 if u!=eps)
        result=scale(add_clear(parity[zz],parity[z]),scalar)
        truth=scale(fourier(x,y,w),H**2*D**5)
        assert scale(result,S(1).shift(3))==truth
        assert any(t.d for t in truth)
        stats["cleared_coordinates"]+=4
        if w==(2,0): out=result[0]
    return out


def branch_test():
    B=[chart(nu,2) for nu in range(4)]
    T=[v[-1] for v in B]
    assert len({v[0] for v in T})==4
    deriv=[prod(t-z for j,z in enumerate(T) if j!=i) for i,t in enumerate(T)]
    def divided(t,i):
        return prod(t-z for j,z in enumerate(T) if j!=i)
    data={(i,j):cleared(x,y) for i,x in enumerate(B) for j,y in enumerate(B)}
    for a,b in product(range(4),repeat=2):
        v=sum((z*divided(T[a],i)*divided(T[b],j) for (i,j),z in data.items()),S())
        assert v==data[a,b]*deriv[a]*deriv[b]
        stats["diagonal_selections"]+=1
    # Interpolation points not on either distinguished fiber.
    generic=[z*divided(S(101),i)*divided(S(103),j) for (i,j),z in data.items()]
    assert all(x.d for x in generic)
    assert all(sum(generic,S())!=x for x in generic)
    stats["generic_branch_terms"]=len(generic)


def mul(a,b,m):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return [t%m for t in c]


def poly(roots,m):
    f=[1]
    for a in roots: f=mul(f,[-a,1],m)
    return f


def evaluate(f,x,m):
    return sum(c*pow(x,i,m) for i,c in enumerate(f))%m


def companion_trace(f,g,m):
    # Literal trace of multiplication in the monic power basis.
    n=len(f)-1
    assert f[-1]==1
    result=0
    for i in range(n):
        v=[0]*i+g+[0]*n
        for j in range(len(v)-1,n-1,-1):
            for k in range(n): v[j-n+k]=(v[j-n+k]-v[j]*f[k])%m
        result+=v[i]
    return result%m


def selector_test():
    rng=Random(90125)
    for p in (2,3,5,7):
        for e in (1,2,4):
            m=p**e
            for _ in range(18):
                n=p
                a=rng.randrange(m)
                roots=[a]+[(a+1+p*rng.randrange(m))%m for _ in range(n-1)]
                coords=[rng.randrange(m) for _ in roots]
                f=poly(roots,m)
                fp=[i*x%m for i,x in enumerate(f)][1:]
                q=poly(roots[1:],m)
                # Negative derivative at lambda=0 of prod (T-a_i-lambda*x_i).
                u=[0]*n
                for i,x in enumerate(coords):
                    fac=poly(roots[:i]+roots[i+1:],m)
                    u=[(z+x*t)%m for z,t in zip(u,fac)]
                v=evaluate(fp,a,m)
                assert v%p!=0 and evaluate(u,a,m)==v*coords[0]%m
                for k in range(5):
                    g=q
                    for i in range(4): g=mul(g,(u if i<k else fp),m)
                    assert companion_trace(f,g,m)==pow(v,5,m)*pow(coords[0],k,m)%m
                    stats["nonunit_rank_traces"]+=1


def saturation_test():
    rng=Random(837)
    for dim in (1,2,4,8):
        for _ in range(500):
            s=rng.randrange(1,17)
            marks=[[rng.randrange(4) for _ in range(dim)] for i in range(s)]
            w=[rng.randrange(15) for i in range(s)]
            m=[rng.randrange(-200,201) for a in range(dim)]
            t=sum(w)
            k=[sum(z*(z+1) for z in v) for v in marks]
            B=[sum((2*v[a]+1)*y for v,y in zip(marks,w)) for a in range(dim)]
            E=sum(x*(x-b) for x,b in zip(m,B))
            E+=sum(v*y*(2*y-t) for v,y in zip(k,w))
            E+=sum(w[i]*w[j]*sum((x+y+1)**2 for x,y in zip(marks[i],marks[j]))
                   for i in range(s) for j in range(i))
            assert 4*E==sum((2*x-y)**2 for x,y in zip(m,B))+dim*(t*t-2*sum(y*y for y in w))
            stats["orders"]+=1


if __name__=="__main__":
    assert __debug__
    branch_test()
    selector_test()
    saturation_test()
    print("PASS",dict(stats))
