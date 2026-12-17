"""Exact small-curve audits of composition.md, Python 3.10+, no packages.

All curves live over a quadratic extension of a small field.  G1,G2
generate C_(r*m) x C_m; the marks [r]G1,G2 form the full E[m] basis.
The actual probes use m small for tractability. No huge theta interpolation
is implemented here.  The rank-two elliptic net is constructed independently
by polar recurrence, then checked against Ward and polarization.
"""
from collections import Counter
from functools import lru_cache
from itertools import product,combinations
from math import gcd,isqrt
from random import Random

stats=Counter()
rng=Random(735)


class Ring:
    """u=2^5, 2^6, 3^3, or an odd prime 3 mod 4. Adjoin an anti-rational mark.
    At odd prime u we also support (Z/u^e)[i] with i^2=-1.
    Coordinates use integer encodings, not native integer arithmetic.
    """
    beta=1
    def __init__(self,p,e=1,binary_degree=5):
        self.p,self.e=p,e
        if p in (2,3):
            assert e==1
            poly=(1,0,1,0,0) if p==2 else (-1,-1,0)
            if p==2 and binary_degree==6: poly=(1,1,0,0,0,0)
            d=len(poly)
            u=self.u=p**d
            rep=[[(i//p**j)%p for j in range(d)] for i in range(u)]
            def encode(v):
                return sum(x%p*p**j for j,x in enumerate(v))
            def mul(x,y):
                z=[0]*(2*d-1)
                for i,a in enumerate(x):
                    for j,b in enumerate(y): z[i+j]+=a*b
                for k in range(2*d-2,d-1,-1):
                    for j,w in enumerate(poly): z[k-d+j]-=w*z[k]
                return encode(z[:d])
            plus=[[encode(x+y for x,y in zip(a,b)) for b in rep] for a in rep]
            neg=[encode(-x for x in a) for a in rep]
            times=[[mul(a,b) for b in rep] for a in rep]
            inverse=[None]+[row.index(1) for row in times[1:]]
            self.A=lambda x,y:plus[x][y]
            self.N=lambda x:neg[x]
            self.T=lambda x,y:times[x][y]
            self.I=lambda x:inverse[x]
            self.exponent=u*u-1
            self.const=lambda x:x%p
            if p==2 and binary_degree==6:
                excluded={plus[i][times[i][i]] for i in range(u)}
                self.beta=next(b for b in range(1,u) if b not in excluded)
        else:
            assert p%4==3
            u=self.u=p**e
            self.A=lambda x,y:(x+y)%u
            self.N=lambda x:-x%u
            self.T=lambda x,y:x*y%u
            self.I=lambda x:pow(x,-1,u)
            self.exponent=(p*p-1)*p**(e-1)
            self.const=lambda x:x%u

    def add(self,x,y):
        u=self.u
        return self.A(x%u,y%u)+u*self.A(x//u,y//u)

    def neg(self,x):
        u=self.u
        return self.N(x%u)+u*self.N(x//u)

    def sub(self,x,y):
        return self.add(x,self.neg(y))

    def mul(self,x,y):
        u,A,T,N=self.u,self.A,self.T,self.N
        a,b,c,d=x%u,x//u,y%u,y//u
        bd=T(b,d)
        v=A(T(a,d),T(b,c))
        if self.p==2:
            v=A(v,N(bd)) # theta^2+theta+beta=0
            bd=T(bd,self.beta)
        return A(T(a,c),N(bd))+u*v

    def inv(self,x):
        u=self.u
        a,b=x%u,x//u
        if self.p==2: a=self.A(a,self.N(b))
        conj=a+u*self.N(b)
        norm=self.mul(x,conj)
        assert 0<norm<u
        return self.mul(self.I(norm),conj)

    def div(self,x,y):
        return self.mul(x,self.inv(y))

    @lru_cache(maxsize=32768)
    def unitpower(self,x,k):
        assert x
        k%=self.exponent
        a=1
        while k:
            if k&1: a=self.mul(a,x)
            x=self.mul(x,x)
            k//=2
        return a

    def prod(self,L):
        x=1
        for y in L:
            x=self.mul(x,y)
        return x

    def sum(self,L):
        x=0
        for y in L:
            x=self.add(x,y)
        return x

    def lift(self,x):
        assert self.p>3
        return x%self.p+self.u*(x//self.p)

    def residue(self,x):
        if self.p<=3: return x
        return x%self.u%self.p+self.p*(x//self.u%self.p)


class Curve:
    """y^2 + a1*x*y = x^3 + a2*x^2 + a4*x + a6."""
    def __init__(self,F,a6):
        self.F=F
        self.a1=int(F.p==2)
        self.a2={2:F.beta,3:2}.get(F.p,0)
        self.a4=int(F.p>3)
        self.a6=a6
        assert (a6!=0)==(F.p<=3)

    def rhs(self,x):
        F=self.F
        return F.add(F.mul(x,F.add(F.mul(x,F.add(x,self.a2)),self.a4)),self.a6)

    def Z(self,P):
        x,y=P
        F=self.F
        return F.add(F.add(y,y),F.mul(self.a1,x))

    def add(self,P,Q):
        if P is None: return Q
        if Q is None: return P
        F=self.F
        A,T,S,D=F.add,F.mul,F.sub,F.div
        x,y=P
        u,v=Q
        if x==u:
            if y!=v or not self.Z(P): return None
            slope=D(S(A(T(A(T(F.const(3),x),F.const(2*self.a2)),x),self.a4),
                      T(self.a1,y)),self.Z(P))
        else:
            slope=D(S(v,y),S(u,x))
        x3=S(S(T(slope,A(slope,self.a1)),self.a2),A(x,u))
        y3=S(T(slope,S(x,x3)),A(y,T(self.a1,x3)))
        return x3,y3

    def mul(self,P,k):
        assert k>=0
        R=None
        while k:
            if k&1: R=self.add(R,P)
            P=self.add(P,P)
            k//=2
        return R

    def orbit(self,P,n):
        L=[None]
        for j in range(n):
            L.append(self.add(L[-1],P))
            if L[-1] is None:
                if j+1==n: return L[:-1]
                return None
        return None

    def candidates(self,anti):
        F=self.F
        u=F.u
        if self.a1:
            return [(x,y+u*(x if anti else 0)) for x,y in product(range(u),repeat=2)
                    if F.mul(y+u*(x if anti else 0),F.add(y+u*(x if anti else 0),x))==self.rhs(x)]
        roots={}
        for y in range(u):
            z=y*u if anti else y
            roots.setdefault(F.mul(z,z),[]).append(z)
        return [(x,y) for x in range(u) for y in roots.get(self.rhs(x),[])]

    def rankone(self,P):
        F=self.F
        x,y=P
        C,T,A,S=F.const,F.mul,F.add,F.sub
        Z=self.Z(P)
        b2=C(self.a1**2+4*self.a2)
        b4=C(2*self.a4)
        b6=T(C(4),self.a6)
        b8=S(T(b2,self.a6),C(self.a4**2))
        def ev(seq):
            return F.sum(T(T(C(c),b),F.unitpower(x,i) if x else int(not i)) for c,b,i in seq)
        W3=ev([(3,1,4),(1,b2,3),(3,b4,2),(3,b6,1),(1,b8,0)])
        W4=T(Z,ev([(2,1,6),(1,b2,5),(5,b4,4),(10,b6,3),
                  (10,b8,2),(1,S(T(b2,b8),T(b4,b6)),1),(1,S(T(b4,b8),T(b6,b6)),0)]))
        W=[0,1,Z,W3,W4]
        @lru_cache(None)
        def at(n):
            if n<5: return W[n]
            b=1 if n%2 else 2
            u,v=(n+b)//2,(n-b)//2
            def term(i,j):
                return F.prod([at(i+1),at(i-1),at(j),at(j)])
            return F.div(S(term(u,v),term(v,u)),at(b))
        return at


def fixture(p,r,m):
    F=Ring(p,binary_degree=6 if (p,m)==(2,5) else 5)
    u=F.u
    for a6 in (range(1,u) if p<=3 else [0]):
        C=Curve(F,a6)
        pts=C.candidates(False)
        N=len(pts)+1
        if N%(m*r): continue
        anti=C.candidates(True)
        N2=len(anti)+1
        if N2%m: continue
        def find(candidates,order):
            for P in candidates:
                if C.orbit(P,order): return P
        G1=find(pts,m*r)
        G2=find(anti,m)
        if not (G1 and G2): continue
        assert G2[1]>=u and G1[1]<u
        return C,G1,G2
    raise AssertionError(("no fixture",p,r,m))


def lift_prime(C0,G,n,e):
    """Independent Hensel lift on x via the division polynomial, then on y."""
    p=C0.F.p
    assert p>3
    C=Curve(Ring(p,e),0)
    F=C.F
    x,y=map(F.lift,G)
    a=p
    for _ in range(1,e):
        # For odd n the division polynomial is independent of y on the
        # curve. Lift y over every x trial, including x+a.
        def local_y(z):
            # Here y is a unit. Newton also converges at x+a.
            result=y
            for _ in range(e):
                result=F.div(F.add(result,F.div(C.rhs(z),result)),2)
            return result
        def root(z):
            return C.rankone((z,local_y(z)))(n)
        w,w1=root(x),root(x+a)
        assert w<F.u and w1<F.u and w%a==w1%a==0
        k=-(w//a)*pow((w1-w)//a,-1,p)%p
        x+=k*a
        y=local_y(x)
        a*=p
    assert C.rankone((x,y))(n)==0
    assert F.mul(y,y)==C.rhs(x)
    assert C.orbit((x,y),n)
    return C,(x,y)



def weil_test(C,G,H,n,m):
    """Miller on translated disjoint divisors, no cyclic-group promise."""
    F=C.F
    def neg(P):
        if P is None: return None
        x,y=P
        return x,F.neg(F.add(y,F.mul(C.a1,x)))

    def ratio(U,V,B):
        if B is None: raise ZeroDivisionError
        W=C.add(U,V)
        if U is None or V is None: return W,1
        x,y=U
        u,v=V
        a,b=B
        if W is None:
            z=F.sub(a,x)
            if not z: raise ZeroDivisionError
            return W,z
        if U==V:
            dx=F.add(F.mul(F.add(F.mul(F.const(3),x),F.const(2*C.a2)),x),C.a4)
            s=F.div(F.sub(dx,F.mul(C.a1,y)),C.Z(U))
        else:
            s=F.div(F.sub(v,y),F.sub(u,x))
        line=F.sub(F.sub(b,y),F.mul(s,F.sub(a,x)))
        vert=F.sub(a,W[0])
        if not (line and vert): raise ZeroDivisionError
        return W,F.div(line,vert)

    def miller(P,B):
        U=P
        f=1
        for t in bin(n)[3:]:
            U,z=ratio(U,U,B)
            f=F.prod([f,f,z])
            if t=="1":
                U,z=ratio(U,P,B)
                f=F.mul(f,z)
        assert U is None
        return f

    def pair(P,Q):
        if Q is None: return 1
        for j in range(1,n):
            B=C.mul(P,j)
            try:
                a,b=miller(P,C.add(Q,B)),miller(P,B)
                c,d=miller(Q,C.add(P,neg(B))),miller(Q,neg(B))
            except ZeroDivisionError:
                continue
            stats["miller_max_trials"]=max(stats["miller_max_trials"],j)
            return F.div(F.mul(a,d),F.mul(b,c))
        return None  # the theorem uses direct comparison on short orders

    z=pair(G,H)
    if n<40 and z is None: return
    assert z and F.unitpower(z,m)==1
    assert all(F.unitpower(z,i)!=1 for i in range(1,m))
    for a,b in product((0,2,n//3,n//5,n-1),range(m)):
        Q=C.add(C.mul(G,a),C.mul(H,b))
        assert C.mul(Q,n) is None
        w=pair(G,Q)
        if n<40 and w is None: continue
        assert w==F.unitpower(z,b)
        assert (w==1)==(b==0)
        stats["weil_member" if not b else "weil_nonmember"]+=1

def net(C,G1,G2,L,m):
    F=C.F
    A,T,D,S=F.add,F.mul,F.div,F.sub
    powu=F.unitpower
    G,H=C.orbit(G1,L),C.orbit(G2,m)
    assert G and H and set(G).intersection(H)=={None}
    U,V=C.rankone(G1),C.rankone(G2)
    assert U(L)==V(m)==0
    W={(i,0):U(i) for i in range(L+3)}
    W.update({(0,j):V(j) for j in range(m+3)})
    W[1,1]=1
    for j in range(1,m+2):
        x=C.add(G1,H[j%m])[0]
        W[1,j+1]=D(T(S(G2[0],x),T(W[1,j],W[1,j])),W[1,j-1])
    for j in range(1,m):
        for i in range(1,L+2):
            x=C.add(G[i%L],H[j])[0]
            W[i+1,j]=D(T(S(G1[0],x),T(W[i,j],W[i,j])),W[i-1,j])

    def phase(a,b):
        rho=D(F.prod([a(1),a(1),b]),a(2))
        return rho,D(a(1),rho)
    rho,xx=phase(lambda k:U(L+k),U(2))
    eta,yy=phase(lambda k:V(m+k),V(2))
    xy=D(W[L,1],rho)
    yx=D(W[1,m],eta)
    assert powu(xy,m)==powu(yx,L)
    @lru_cache(maxsize=32768)
    def value(a,b):
        h,i=divmod(a,L)
        k,j=divmod(b,m)
        return F.prod([W[i,j],powu(rho,h*h),powu(eta,k*k),
                       powu(xx,h*i),powu(xy,h*j),powu(yy,k*j),powu(yx,k*a)])
    assert all(value(i,j)==v for (i,j),v in W.items())
    for _ in range(120):
        v,w,t=([rng.randint(-4*L,4*L),rng.randint(-4*m,4*m)] for _ in range(3))
        def ward(a,b,c):
            return F.prod([value(a[0]+b[0],a[1]+b[1]),value(a[0]-b[0],a[1]-b[1]),
                           value(*c),value(*c)])
        assert F.sum([ward(v,w,t),ward(w,t,v),ward(t,v,w)])==0
        assert value(-v[0],-v[1])==F.neg(value(*v))
        P=C.add(G[v[0]%L],H[v[1]%m])
        Q=C.add(G[w[0]%L],H[w[1]%m])
        if P and Q:
            assert ward(v,w,(1,0))==F.prod([S(Q[0],P[0]),value(*v),value(*v),value(*w),value(*w)])
        stats["ward"]+=1
    def changed(*cols):
        B=[value(*a) for a in cols]
        pairs=[(i,j,value(a[0]+b[0],a[1]+b[1])) for i,a in enumerate(cols) for j,b in enumerate(cols) if j>i]
        assert all(B) and all(c for i,j,c in pairs)
        @lru_cache(maxsize=8192)
        def evaluate(*v):
            assert len(v)==len(cols)
            total=sum(v)
            z=value(*(sum(x*c[i] for x,c in zip(v,cols)) for i in range(2)))
            if not z: return z
            return F.prod([z]+[powu(b,x*(total-2*x)) for x,b in zip(v,B)]
                           +[powu(c,-v[i]*v[j]) for i,j,c in pairs])
        return evaluate
    return changed


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def conic(M):
    squares={a*a%M:a for a in range(M)}
    return next((a,squares[(-1-a*a)%M]) for a in range(M) if (-1-a*a)%M in squares)


def basis(M):
    a,b=conic(M)
    h=pow(2,-1,M)
    return ((1,0,a,b),(0,1,-b,a),
            tuple(h*x%M for x in (1,0,-a,-b)),tuple(h*x%M for x in (0,1,b,-a)))


def plane(basis,x,r):
    e1,e2,d1,d2=basis
    u=tuple((a+x*b)%r for a,b in zip(e1,d2))
    v=tuple((a-x*b)%r for a,b in zip(e2,d1))
    return u,v


def bezout_powers(F,a,b,m,n):
    # Recover an unknown unit U from a=U^m,b=U^n.
    assert gcd(m,n)==1
    i=pow(m,-1,n)
    j=(1-i*m)//n
    u=F.mul(F.unitpower(a,i),F.unitpower(b,j))
    assert F.unitpower(u,m)==a and F.unitpower(u,n)==b
    return u


def joint(C,changed,r,m,M,x,basis0,mark_scale=1):
    F=C.F
    powu=F.unitpower
    P,Q,S=(m,0),(m*x,0),(m*(x+1),0)
    D=((M*mark_scale*r,0),(0,M*mark_scale))
    def gamma(B):
        W=changed(B)
        return bezout_powers(F,F.div(W(1),W(M+1)),F.div(W(2),W(M+2)),M+2,M+4)
    GP,GQ,GS=map(gamma,(P,Q,S))
    GS=F.div(GS,F.mul(GP,GQ))
    def beta(B,G):
        ans=[]
        for d in D:
            W=changed(B,d)
            z=F.inv(F.mul(powu(G,M),W(M,1)))
            w=F.div(F.mul(W(1,1),W(0,m+1)),F.mul(W(1,m+1),W(0,1)))
            ans.append(bezout_powers(F,z,w,M,m))
        return tuple(ans)
    BP=beta(P,GP)
    BQ=beta(Q,GQ)
    W4=changed(P,Q,*D)
    W3=changed(P,*D)
    e1,e2,d1,d2=basis0
    def h0(C,j,k):
        a=tuple(j*s+k*t for s,t in zip(e1,e2))
        b=tuple(j*s-k*t for s,t in zip(d2,d1))
        aa,bb,ab=dot(a,a),dot(b,b),dot(a,b)
        assert aa%M==bb%M==ab%M==0
        z=F.prod([powu(GP,aa//M),powu(GQ,bb//M),powu(GS,ab//M)])
        for i,(s,t) in enumerate(zip(a,b)):
            c=C[2*i:2*i+2]
            z=F.mul(z,W4(s,t,*c))
            for q in range(2):
                z=F.prod([z,powu(BP[q],s*c[q]),powu(BQ[q],t*c[q])])
        return z
    def compact(C,w):
        # Independent direct substitution from the known relation Q=xP.
        assert dot(w,w)%r==0
        assert M==r
        z=powu(GP,dot(w,w)//r)
        for i,s in enumerate(w):
            c=C[2*i:2*i+2]
            z=F.prod([z,W3(s,*c),powu(BP[0],s*c[0]),powu(BP[1],s*c[1])])
        return z
    return h0,compact,GP,GQ,GS,BP,BQ


def rows_for(r,u,v):
    rows=[]
    for z in product(range(-isqrt(r),isqrt(r)+1),repeat=4):
        if dot(z,z)==r and not dot(z,u)%r and not dot(z,v)%r and next(t for t in z if t)>0:
            rows.append(z)
    assert len(rows)==4 and all(dot(a,b)==0 for a,b in combinations(rows,2))
    return rows


def check(p,m,r,M,x,e=1):
    assert gcd(M,p*m)==1 and M%r==0 and x not in (0,1,r-1)
    C,G,H=fixture(p,r,m)
    if e>1:
        C0=C
        C,G=lift_prime(C0,G,m*r,e)
        _,H=lift_prime(C0,H,m,e)
    F=C.F
    if e==1:
        weil_test(C,G,H,m*r,m)
    changed=net(C,G,H,r*m,m)
    b=basis(M)
    c=M//r
    u,v=plane(b,x,r)
    rows=rows_for(r,u,v)
    H0,_,*HM=joint(C,changed,r,m,M,x,b)
    Href,direct,*Hr=joint(C,changed,r,m,r,x,b,c)
    assert all(F.unitpower(y,c)==z for y,z in zip(Hr[:3],HM[:3]))
    assert Hr[3:]==HM[3:]
    def w(j,k):
        return tuple((j*a+k*b)%r for a,b in zip(u,v))
    for _ in range(125):
        a=tuple(rng.randint(-m,m) for _ in range(8))
        j,k=rng.randrange(-M,M+1),rng.randrange(-M,M+1)
        z=H0(a,j,k)
        assert z==Href(a,j,k)==direct(a,w(j,k))==H0(a,j+r,k-r)
        stats["joint_labels"]+=1
        stats["zero_joint"]+=not z

    # Exact two-stage repetition with one arbitrary offset.
    a=tuple(rng.randrange(-m,m) for _ in range(8))
    a4=tuple(4*t for t in a)
    reference=F.sum(direct(a4,w(j,k)) for j,k in product(range(r),repeat=2))
    line=[F.sum(H0(a4,2*j,4*k) for j in range(r)) for k in range(r)]
    for k,t in enumerate(line):
        assert t==F.sum(direct(a4,w(j,4*k)) for j in range(r))
    def inner(k):
        return F.sum(line[k%r] for _ in range(c))
    actual=F.sum(inner(k) for k in range(M))
    assert actual==F.mul(F.const(c*c),reference)

    # Probe every point on one cyclic m-grid by the three-column formula.
    # For prime-power lifts, compare actual vanishing in the ring too.
    W=changed((m,0),(r*M,0))
    tab=[[F.mul(W(s,t),F.unitpower(Hr[3][0],s*t)) for s in range(r)] for t in range(m)]
    directions=[]
    for j,k in product(range(r),repeat=2):
        z=w(j,k)
        directions.append((*z,F.unitpower(Hr[0],dot(z,z)//r)))
    hits=0
    for z in product(range(m),repeat=4):
        a1,a2,a3,a4=map(tab.__getitem__,z)
        val=F.sum(F.prod((a1[i],a2[j],a3[k],a4[l],g)) for i,j,k,l,g in directions)
        expect=any(dot(row,z)%m==0 for row in rows)
        assert (val==0)==expect==(F.residue(val)==0),(p,r,m,M,x,z,val,expect)
        hits+=expect
        stats["grid_points"]+=1
    assert hits==m**4-(m-1)**4
    print(f"PASS p={p}, precision={e}, m={m}, r={r}, M={M}, x={x}, "
          f"ord(Q)={r//gcd(r,x)}, a6={C.a6}, grid hits={hits}/{m**4}",flush=True)


if __name__=="__main__":
    assert __debug__
    for case in [(2,3,5,25,2),(2,5,7,49,2),(3,7,5,25,3),(419,7,15,45,5),
                 (419,5,21,63,6),(419,7,15,45,5,3),(1399,7,25,125,5)]:
        check(*case)
    print(dict(stats))
