#!/usr/bin/env python3
"""Finite, exact checks for the two mathematical notes. Standard library only.
No elliptic logarithm solver. Run with Python 3.10+ without -O.
"""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, comb

def multiply(a,b,K,p):
    out=defaultdict(int)
    for (i,j),u in a.items():
        for (h,l),v in b.items():
            if i+h<=K:
                out[i+h,j+l]=(out[i+h,j+l]+u*v)%p
    return {k:v for k,v in out.items() if v}

def power(a,m,K,p):
    r={(0,0):1}
    while m:
        if m&1: r=multiply(r,a,K,p)
        m//=2
        if m: a=multiply(a,a,K,p)
    return r

def tri(i): return i*(i-1)//2
def sign(i): return 1-2*(i%2)

def check_theta():
    # Compare both sides as Laurent polynomials, without dividing at Z=1.
    # Lambda = -Theta_Z(1,t).
    count=0
    for K in (1,3,9,19,40):
        L=range(-isqrt(2*K)-2,isqrt(2*K)+4)
        theta={(tri(l),l):sign(l) for l in L if tri(l)<=K}
        lam=Counter()
        for (h,l),v in theta.items(): lam[h,0]-=l*v
        for p,b in [(2,2),(2,4),(2,8),(3,3),(3,9),(5,5),(7,7),(5,25)]:
            lhs=multiply(lam,power(theta,b-1,K,p),K,p)
            rhs=Counter()
            # Expand both nonzero cones. Use only unpaired terms when nu=0.
            for l in L:
                base=b*tri(l)
                if base>K: continue
                if l<=0:
                    for k in range(b*(1-2*l)):
                        rhs[base,b*l+k]+=sign(l)
                for nu in L:
                    if not nu: continue
                    for k in range(-K-1,K+1):
                        chi=int(nu>=0)-int(k<0)
                        e=base+tri(nu+1)+nu*k
                        if chi and e<=K:
                            assert e>=0
                            rhs[e,b*l+k]+=chi*sign(l+nu)
            rhs={k:v%p for k,v in rhs.items() if v%p}
            assert rhs==lhs, (K,p,b)
            # Reflection at nu=0 with the centered square (2*l-1)^2.
            for l in L:
                k=abs(b*(2*l-1))+3
                l1,k1=1-l,k+b*(2*l-1)
                assert (tri(l),b*l+k,sign(l))==(tri(l1),b*l1+k1,-sign(l1))
            count+=1
    return count

def check_slopes():
    count=0
    for K,B,g in [(6,5,1),(22,5,2),(63,5,1),(48,17,1),(115,5,2)]:
        for v,k in product(range(-isqrt(2*K)-3,isqrt(2*K)+4),range(-2*K-1,2*K+1)):
            H=[int(v>=0)]+[int(8*K*v>=B**(2*j)*(2*k+1)) for j in range(g+1)]+[int(k<0)]
            ds=[a-b for a,b in zip(H,H[1:])]
            assert sum(map(abs,ds))==abs(H[0]-H[-1])
            if tri(v+1)+v*k<=K and H[0]!=H[-1]:
                assert tri(v+1)+v*k>=0
                if ds[0]: assert v==0 and k>=0
                for j in range(g):
                    if ds[j+1]:
                        assert 2*abs(v)<=B**(j+1) and abs(k)*B**j<=B**j+2*K
                if ds[-1]: assert abs(k)*B**g<=B**g+2*K and v*v<=2*K
            count+=1
    return count

def digits(i,R,t,a):
    # Arithmetic in Z[T]/(T^2-tT+R), including non-reduced examples.
    u,v=i,0
    out=[]
    for _ in range(a):
        x=(u+R//2)%R-R//2
        out.append(x)
        h=(u-x)//R
        u,v=v+t*h,-h
    return out+[u,v]

def unpack(xs,R,t):
    u=v=0
    for x in reversed(xs): u,v=x-R*v,u+t*v
    return u,v

def check_digits():
    count=0
    for R in (16,17,25,64,81,256):
        for t in range(-isqrt(4*R),isqrt(4*R)+1):
            for i in list(range(-99,100))+[2**315+19,2**500-1,0]:
                n=max(3,abs(i).bit_length()+2)
                a=(4*n+(R.bit_length()-2))//(R.bit_length()-1)+2
                xs=digits(i,R,t,a)
                assert unpack(xs,R,t)==(i,0)
                assert max(map(abs,xs))<=8*R
                count+=1
    return count

def check_isolation():
    # Exact linear slice, cyclic odd-order group relation, interval and parities.
    count=0
    for R,t in [(2,1),(3,-2),(4,4),(5,0)]:
        samples=[]
        for x in product(range(-3,4),repeat=5):
            u,v=unpack(x,R,t)
            if v==0:
                samples.append((sum(i*i for i in x),tuple(i%2 for i in x),u))
        for m in (3,5,7,9,11,15):
            for res in range(m):
                for lo,hi in [(-40,40),(1,5),(0,20),(3,23),(-15,-2)]:
                    pool=[(j,w) for j,w,u in samples if lo<=u<=hi and u%m==res]
                    if pool:
                        J=min(j for j,w in pool)
                        par=[w for j,w in pool if j==J]
                        assert len(par)==len(set(par))
                    count+=1
    return count

def pmul(f,g,N,M):
    r=[0]*N
    for i,a in enumerate(f[:N]):
        if a:
            for j,b in enumerate(g[:N-i]): r[i+j]=(r[i+j]+a*b)%M
    return r

def inv(f,N,M):
    g=[pow(f[0],-1,M)]
    for i in range(1,N):
        g.append(-g[0]*sum(f[j]*g[i-j] for j in range(1,min(i+1,len(f))))%M)
    return g

def ppow(f,a,N,M):
    if a<0: return ppow(inv(f,N,M),-a,N,M)
    z=[1]+[0]*(N-1)
    while a:
        if a&1: z=pmul(z,f,N,M)
        f=pmul(f,f,N,M)
        a//=2
    return z

def stream_power(f,a,N,p,e,adversarial):
    h=0
    while p**(h+1)<=N: h+=1
    M=p**(e+h)
    g=[pow(f[0],a,M)]
    for k in range(1,N):
        y=sum(((a+1)*i-k)*f[i]*g[k-i] for i in range(1,min(k+1,len(f))))%M
        d=gcd(k,M)
        assert y%d==0
        v=(y//d)*pow((k//d)*f[0],-1,M//d)%(M//d)
        g.append(v+((d-1)*(M//d) if adversarial else 0))
    return [v%p**e for v in g]

def check_stream():
    count=0
    for p,e in product((2,3,5,7),(1,2,4)):
        for N in (8,33,86,129):
            for a in (-57,-2,-1,0,3,18,1234567):
                f=[p+1,-2,5,0,7,-4]
                want=ppow(f,a,N,p**e)
                for bad in (True,False):
                    assert stream_power(f,a,N,p,e,bad)==want
                    count+=1
    return count

def check_residue():
    count=0
    for M in (2,3,4,9,25,35):
        for K in (2,5,12,17):
            N=K+2
            S=[0,-1,2,-3,1]+[0]*N
            der=[i*S[i] for i in range(1,N+1)]
            h=[(i*i+5*i+3)%M for i in range(N)]
            # h(t) = sum_i b_i S(t)^i. Compute b_i by triangular solving.
            rem=h[:]
            total=0
            for i in range(K+1):
                z=ppow(S,i,N,M)
                a=rem[i]*pow(z[i],-1,M)%M
                total+=a
                rem=[(v-a*w)%M for v,w in zip(rem,z)]
            F=ppow(S[1:],-K-1,N,M)
            F=pmul(F,der,N,M)
            F=pmul(F,inv([1]+[-v for v in S[1:]],N,M),N,M)
            assert total%M==pmul(F,h,N,M)[K]
            count+=1
    return count

def check_ct():
    # u=t^2(1+v+u^2), v=t^2(2-u+uv), G=1+2u+v^2.
    # CT of G det(I-Phi') prod (1-Phi_i/u_i)^(-1), at all powers below N.
    count=0
    for M,N in product([2,3,4,9,25],[5,10,15]):
        def mul(A,B):
            z=defaultdict(int)
            for (t,i,j),a in A.items():
                for (s,k,l),b in B.items():
                    if t+s<N: z[t+s,i+k,j+l]=(z[t+s,i+k,j+l]+a*b)%M
            return {k:v for k,v in z.items() if v}
        def add(*F):
            z=Counter()
            for A in F: z.update(A)
            return {k:v%M for k,v in z.items() if v%M}
        one={(0,0,0):1}
        gu={(0,0,0):1,(0,1,0):2,(0,0,2):1}
        jac=add(mul({(0,0,0):1,(2,1,0):-2},{(0,0,0):1,(2,1,0):-1}),
                {(4,0,0):1,(4,0,1):-1})
        z=mul(gu,jac)
        for q in [{(2,-1,0):1,(2,-1,1):1,(2,1,0):1},
                  {(2,0,-1):2,(2,1,-1):-1,(2,1,0):1}]:
            v=one
            for _ in range((N-1)//2): v=add(one,mul(v,q))
            z=mul(v,z)
        lhs=[z.get((i,0,0),0) for i in range(N)]
        u=v=[0]*N
        for _ in range(N):
            u2=pmul(u,u,N,M)
            uv=pmul(u,v,N,M)
            u,v=([0,0]+[(int(i==0)+v[i]+u2[i])%M for i in range(N-2)],
                 [0,0]+[(2*int(i==0)-u[i]+uv[i])%M for i in range(N-2)])
        rhs=[(int(i==0)+2*u[i]+w)%M for i,w in enumerate(pmul(v,v,N,M))]
        assert lhs==rhs
        count+=1
    return count

def check_curve():
    # Small fixed field F_5[w]/(w^3+w+1). Curve y^2=x^3+x+1.
    vals=list(product(range(5),repeat=3))
    def add(*xs): return tuple(sum(col)%5 for col in zip(*xs))
    def scl(n,x): return tuple(n*i%5 for i in x)
    def mul(x,y):
        a,b,c=x
        d,e,f=y
        h=b*f+c*e
        k=c*f
        return ((a*d-h)%5,(a*e+b*d-h-k)%5,(a*f+b*e+c*d-k)%5)
    one=(1,0,0)
    zero=(0,0,0)
    def fpow(x,e):
        y=one
        while e:
            if e&1: y=mul(y,x)
            x=mul(x,x)
            e//=2
        return y
    sq=defaultdict(list)
    for y in vals: sq[mul(y,y)].append(y)
    pts=[(x,y) for x in vals for y in sq[add(fpow(x,3),x,one)]]
    assert len(pts)+1==108
    assert digits(17,5,-3,3)==[2,1,-2,-1,-1]
    assert unpack([2,1,-2,-1,-1],5,-3)==(17,0)
    def opp(P): return P if P is None else (P[0],scl(-1,P[1]))
    def plus(P,Q):
        if P is None: return Q
        if Q is None: return P
        if opp(P)==Q: return None
        x,y=P
        u,v=Q
        if P==Q: m=mul(add(scl(3,mul(x,x)),one),fpow(scl(2,y),123))
        else: m=mul(add(v,scl(-1,y)),fpow(add(u,scl(-1,x)),123))
        X=add(mul(m,m),scl(-1,x),scl(-1,u))
        return X,add(mul(m,add(x,scl(-1,X))),scl(-1,y))
    def pi(P): return P if P is None else tuple(fpow(c,5) for c in P)
    def twice(P): return plus(P,P)
    def net(P,Q):
        # v=(2,-1), confluent determinant with tangent at P and point -Q.
        x,y=P
        u,v=Q
        return add(mul(scl(2,y),add(y,v)),mul(add(u,scl(-1,x)),add(scl(3,mul(x,x)),one)))
    sub={twice(twice(P)) for P in pts}-{None}
    assert len(sub)==26
    hits=count=0
    for P in sub:
        assert plus(plus(pi(pi(P)),plus(twice(pi(P)),pi(P))),plus(twice(twice(P)),P)) is None
        for Q in sub:
            if Q[0]==P[0]: continue
            W=net(P,Q)
            assert (W==zero)==(twice(P)==Q)
            hits+=int(W==zero)
            for lengths in ((1,2),(2,1),(1,1,1)):
                U,V=P,Q
                val=one
                j=0
                for r in lengths:
                    assert net(U,V)==fpow(W,5**j)
                    val=mul(val,fpow(net(U,V),5**r-1))
                    for _ in range(r): U,V=pi(U),pi(V)
                    j+=r
                assert val==fpow(W,124)
                assert val==(zero if Q==twice(P) else one)
                count+=1
    assert 0<hits<len(sub)
    return count

def check_blocks():
    # Reconstruct a high-degree product in T^L=xi blocks, then apply
    # the low-degree evaluation or derivative functional. Includes prime powers.
    count=0
    for p,e in [(101,1),(103,2),(127,3)]:
        M=p**e
        for K in [7,16,31,53]:
            N=K+2
            L=next(i for i in range(1,N+1) if i**3>=N**2)
            H=(N+L-1)//L
            def red(f,xi):
                y=[0]*L
                for i,c in enumerate(f):
                    y[i%L]=(y[i%L]+c*pow(xi,i//L,M))%M
                return y
            def interp(nodes):
                for x in nodes:
                    w=[1]
                    for y in nodes:
                        if y==x: continue
                        w=pmul(w,[-y,1],len(w)+1,M)
                        w=[a*pow(x-y,-1,M)%M for a in w]
                    yield x,w
            f=[1]+[i**3+2*i+1 for i in range(1,N)]
            f0=f[:L-1]
            delta=[0]*(L-1)+f[L-1:]
            for a in [-23,0,8,1000]:
                want=ppow(f,a,N,M)
                size=1+(2*H+2)*(N-1)//L
                assert size<p
                got=[0]*N
                for xi,w in interp(range(1,size+1)):
                    block=[0]*L
                    zj=[1]+[0]*(L-1)
                    d=red(delta,xi)
                    for j in range(2*H+2):
                        if a>=0 and j>a: break
                        b=comb(a,j) if a>=0 else sign(j)*comb(j-a-1,j)
                        short=stream_power(f0,a-j,N,p,e,True)
                        term=red(pmul(red(short,xi),zj,2*L,M),xi)
                        block=[(x+b*y)%M for x,y in zip(block,term)]
                        zj=red(pmul(zj,d,2*L,M),xi)
                    for i in range(N): got[i]=(got[i]+block[i%L]*w[i//L])%M
                assert got==want
                for c in [1,3,17]:
                    assert sum((got[j]-want[j])*pow(c,j,M) for j in range(K+1))%M==0
                    assert sum((got[j]-want[j])*j*pow(c,j-1,M) for j in range(1,N))%M==0
                    count+=1
    return count

def check_geometric():
    count=0
    for p,c in [(101,2),(103,5),(127,3)]:
        M=p**2
        for N in [5,12,27,50]:
            assert all(pow(c,i,p)!=1 for i in range(1,N+1))
            P=[(-1)**N*pow(c,N*(N-1)//2,M)%M]
            for j in range(1,N+1):
                P.append(P[-1]*(pow(c,N,M)-pow(c,j-1,M))*pow(pow(c,N-1,M)*(1-pow(c,j,M)),-1,M)%M)
            want=[1]
            for j in range(N): want=pmul(want,[-pow(c,j,M),1],len(want)+1,M)
            assert P==want
            for m in range(N):
                v=pow(c,m,M)
                L=[]
                for j in range(N):
                    L.append((((L[-1] if j else 0)-P[j])*pow(v,-1,M))%M)
                assert pmul(L,[-v,1],N+1,M)==P
                count+=1
    return count

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Remove -O to enable assertions.")
    names=[check_theta,check_slopes,check_digits,check_isolation,check_stream,check_residue,check_ct,check_curve,check_blocks,check_geometric]
    for test in names: print(f'{test.__name__:<20} {test():>8}   OK')
