"""Astra's independent squarefree-degree checks. Python 3.10+, no packages.
Includes a complete X0(15) projector at p=691 via two independent routes:
24 geometric cyclic kernels and four formal cusp power sums.
"""
from array import array
from collections import Counter
from itertools import product
from math import gcd,isqrt,lcm
from random import Random
import sys

stats=Counter()


def isprime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def divisors(n):
    return [k for k in range(1,n+1) if not n%k]


def squarefree(n):
    return all(n%(a*a) for a in range(2,isqrt(n)+1))


def sieve():
    for D in range(3,10001):
        if not ((D%4==3 and squarefree(D)) or (D%4==0 and D//4%4 in (1,2)
                                                   and squarefree(D//4))):
            continue
        u=next(a for a in range((D+1)%2,1000,2) if squarefree(a*a+D))
        d=u*u+D
        assert d%2 and squarefree(d)
        stats["fundamental"]+=1
        stats["composite"]+=not isprime(d)
        stats["max_u"]=max(stats["max_u"],u)


def poly_mul(f,g,p):
    # Kronecker packing with nonnegative residues, guard exactness.
    assert len(f)==len(g)
    n=len(f)
    assert n*p*p<2**64 and array("Q").itemsize==8 and sys.byteorder=="little"
    x=int.from_bytes(array("Q",f).tobytes(),"little")
    y=int.from_bytes(array("Q",g).tobytes(),"little")
    t=(x*y)&((1<<(64*n))-1)
    a=array("Q")
    a.frombytes(t.to_bytes(8*n,"little"))
    return [v%p for v in a]


def add(f,g,p):
    assert len(f)==len(g)
    return [(x+y)%p for x,y in zip(f,g)]


def scale(f,k,p):
    return [(x*k)%p for x in f]


def sub(f,g,p):
    return add(f,scale(g,-1,p),p)


def constant(n,x=1):
    return [x]+[0]*(n-1)


def inverse(f,p):
    g=[pow(f[0],-1,p)]
    for j in range(1,len(f)):
        g.append((-g[0]*sum(f[i]*g[j-i] for i in range(1,j+1)))%p)
    return g


def power(f,k,p):
    if k<0: return power(inverse(f,p),-k,p)
    z=constant(len(f))
    while k:
        if k&1: z=poly_mul(z,f,p)
        k>>=1
        if k: f=poly_mul(f,f,p)
    return z


def expand(f,b,n):
    return [f[i//b] if not i%b else 0 for i in range(n)]


def evaluate(f,z,p):
    s=0
    for y in reversed(f): s=(s*z+y)%p
    return s


def D(n,j,p,step=1):
    f=[0]*n
    for k in range(1,(n-1)//step+1):
        w=pow(k,j,p)
        for i in range(k*step,n,k*step):
            f[i]=(f[i]+w)%p
    return f


def tate(n,j,p,step=1):
    # c6 is negative in the long Weierstrass convention.
    assert j in (4,6)
    f=scale(D(n,j-1,p,step),240 if j==4 else 504,p)
    f[0]=1 if j==4 else p-1
    return f


def theta(z,p,n,step):
    f=[0]*n
    for j in range(-isqrt(2*n)-3,isqrt(2*n)+4):
        t=step*(j*(j-1)//2)
        if t<n: f[t]=(f[t]+(-1 if j%2 else 1)*pow(z,j,p))%p
    return f


def lam(n,p,step):
    f=[0]*n
    for j in range(isqrt(2*n)+1):
        i=step*(j*(j+1)//2)
        if i<n: f[i]=(-1 if j%2 else 1)*(2*j+1)%p
    return f


def tate_x(n,p,z,j,b):
    """Tate X(z q^j, q^b), 0<=j<b."""
    f=scale(D(n,1,p,b),-2,p)
    for h in range(-(n//b)-2,n//b+3):
        a=j+h*b
        if not a:
            f[0]=(f[0]+z*pow(1-z,-2,p))%p
        else:
            for k in range(1,(n-1)//abs(a)+1):
                i=k*abs(a)
                f[i]=(f[i]+k*pow(z,k if a>0 else -k,p))%p
    return f


def root(p,a):
    if a==1: return 1
    return next(w for w in range(2,p) if pow(w,a,p)==1 and
                all(pow(w,v,p)!=1 for v in divisors(a) if v<a))


def cone(n,p,U,a,b):
    # Pre-pair ν=0 first.  The returned value still includes Λ(q^b).
    f=[0]*n
    L=isqrt(2*n)+4
    for j in range(L):
        e=a*j*(j+1)//2
        if e>=n: continue
        c=(-1 if j%2 else 1)*pow(U,-j*a,p)
        f[e]=(f[e]+c*sum(pow(U,k,p) for k in range(a*(2*j+1))))%p
    for l in range(-L,L+1):
        e=a*l*(l-1)//2
        if e>=n: continue
        for v in range(-L,L+1):
            if not v: continue
            k=0 if v>0 else -1
            sign=(1 if v>0 else -1)*(-1 if (v+l)%2 else 1)
            h=e+b*(v*(v+1)//2+v*k)
            while h<n:
                assert h>=0 and abs(a*l+k)<=4*(n+b)
                f[h]=(f[h]+sign*pow(U,a*l+k,p))%p
                k+=1 if v>0 else -1
                h+=b*abs(v)
    return f


def cusp_products():
    n=81
    for d in (3,5,15,21,33,35,105):
        p=next(d*i+1 for i in range(6,2000,2) if isprime(d*i+1))
        for b in divisors(d):
            a=d//b
            z=root(p,a)
            H=[tate_x(n,p,pow(z,i,p),0,b) for i in range(1,(a+1)//2)]
            H.extend(tate_x(n,p,pow(z,i,p),j,b)
                     for i in range(a) for j in range(1,(b+1)//2))
            assert len(H)==(d-1)//2
            c=constant(n,(-(a*a-1)*pow(24,-1,p))%p)
            S=add(c,sub(scale(D(n,1,p,a),a*a,p),scale(D(n,1,p,b),d,p),p),p)
            assert S==[sum(q)%p for q in zip(*H)] if H else not any(S)
            A=scale(tate(n,4,p,b),-pow(48,-1,p),p)
            B=scale(tate(n,6,p,b),-pow(864,-1,p),p)
            A1,B1=A[:],B[:]
            for X in H:
                Y=add(X,constant(n,pow(12,-1,p)),p)
                Y2=poly_mul(Y,Y,p)
                V=add(scale(Y2,3,p),A,p)
                W=add(add(scale(poly_mul(Y2,Y,p),5,p),scale(poly_mul(A,Y,p),3,p),p),
                      scale(B,2,p),p)
                A1=sub(A1,scale(V,10,p),p)
                B1=sub(B1,scale(W,14,p),p)
            assert scale(A1,-48,p)==scale(tate(n,4,p,a),a**4,p)
            assert scale(B1,-864,p)==scale(tate(n,6,p,a),a**6,p)
            U=next(k for k in range(2,p) if pow(k,d,p)!=1)
            val=tate_x(n,p,U,0,b)
            h=constant(n)
            for X in H: h=poly_mul(h,sub(val,X,p),p)
            # Compare without inverting a variable theta factor.
            left=scale(poly_mul(poly_mul(h,lam(n,p,a),p),power(theta(U,p,n,b),d,p),p),a,p)
            right=scale(poly_mul(power(lam(n,p,b),d,p),theta(pow(U,a,p),p,n,a),p),
                        pow(U,(d-a)//2,p),p)
            assert left==right
            for Z in (U,1):
                F=cone(n,p,Z,a,b)
                if Z==1: assert F==scale(lam(n,p,a),a,p)
                else: assert poly_mul(F,theta(Z,p,n,b),p)==poly_mul(
                    lam(n,p,b),theta(pow(Z,a,p),p,n,a),p)
                stats["cone_coeffs"]+=n
            stats["cusp_types"]+=1
            stats["kernel_factors"]+=len(H)


def ecadd(P,Q,A,p):
    if P is None: return Q
    if Q is None: return P
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        s=(3*x*x+A)*pow(2*y,-1,p)%p
    else:
        s=(v-y)*pow(u-x,-1,p)%p
    x3=(s*s-x-u)%p
    return x3,(s*(x-x3)-y)%p


def actual_kernels(p,d):
    roots={}
    for y in range(p): roots.setdefault(y*y%p,[]).append(y)
    for c in range(1,p):
        A=-264*c*c%p
        B=1694*c**3%p
        pts=[(x,y) for x in range(p) for y in roots.get((x**3+A*x+B)%p,[])]
        if len(pts)+1==675: break
    assert len(pts)+1==675
    subs={}
    for P in pts:
        R=None
        X=[]
        for i in range(1,d+1):
            R=ecadd(R,P,A,p)
            if R is None:
                if i==d:
                    key=tuple(sorted(set(X)))
                    assert len(key)==(d-1)//2
                    V=sum(3*x*x+A for x in key)
                    W=sum(5*x**3+3*A*x+2*B for x in key)
                    subs[key]=((-48*(A-10*V))%p,(-864*(B-14*W))%p)
                break
            X.append(R[0])
    assert len(subs)==len(set(subs.values()))==24
    return A,B,subs


def family(n,p,A,B):
    ct4,ct6=tate(n,4,p),tate(n,6,p)
    ct43=power(ct4,3,p)
    dt=sub(ct43,power(ct6,2,p),p)
    def invariants(S):
        f=sub(constant(n),S,p)
        f2=power(f,2,p)
        A4=scale(S,A,p)
        A6=add(S,scale(power(S,2,p),B-1,p),p)
        c4=sub(power(f2,2,p),scale(A4,48,p),p)
        c6=sub(sub(scale(poly_mul(f2,A4,p),72,p),power(f2,3,p),p),scale(A6,864,p),p)
        return c4,c6
    def residual(S):
        c4,c6=invariants(S)
        return sub(poly_mul(power(c4,3,p),power(ct6,2,p),p),
                   poly_mul(power(c6,2,p),ct43,p),p)
    S=[0]*n
    derivative=-1728%p
    for i in range(1,n):
        S[i]=-residual(S)[i]*pow(derivative,-1,p)%p
    assert not any(residual(S)) and S[1]==p-1
    c4,c6=invariants(S)
    gamma2=poly_mul(poly_mul(c6,ct4,p),inverse(poly_mul(c4,ct6,p),p),p)
    assert gamma2[0]==1
    assert poly_mul(power(gamma2,2,p),ct4,p)==c4
    assert poly_mul(power(gamma2,3,p),ct6,p)==c6
    return S,gamma2



def variable_theta(U,a,b,n,p):
    # Theta(U(Q^b),Q^a) with powers in the shorter t=Q^b array.
    out=[0]*n
    U1=inverse(U,p)
    up=constant(len(U))
    down=constant(len(U))
    for j in range(isqrt(2*n)+3):
        for h,w in ((j,up),(-j,down)):
            if h==0 and w is down: continue
            s=a*h*(h-1)//2
            if s>=n: continue
            for i in range((n-1-s)//b+1):
                out[s+b*i]=(out[s+b*i]+(-w[i] if h%2 else w[i]))%p
        up=poly_mul(up,U,p)
        down=poly_mul(down,U1,p)
    return out


def x_with_derivative(U,p):
    n=len(U)
    one=constant(n)
    Ui=inverse(U,p)
    diff=sub(one,U,p)
    X=poly_mul(U,power(diff,-2,p),p)
    dX=poly_mul(add(one,U,p),power(diff,-3,p),p)
    up=one
    down=Ui
    for k in range(1,n):
        u=poly_mul(up,U,p)
        v=poly_mul(down,Ui,p)
        for shift in range(k,n,k):
            for i in range(n-shift):
                X[i+shift]=(X[i+shift]+k*(u[i]+down[i]-2*one[i]))%p
                dX[i+shift]=(dX[i+shift]+k*k*(up[i]-v[i]))%p
        up=u
        down=v
    return X,dX


def kernel_at(x,S,G,d,p,proj):
    K=len(G)-1
    n=K+1
    one=constant(n)
    r=scale(sub(G,power(sub(one,S[:n],p),2,p),p),pow(12,-1,p),p)
    u0=2
    x0=u0*pow(1-u0,-2,p)%p
    X=add(constant(n,x0),scale(S[:n],x-x0,p),p)
    target=poly_mul(sub(X,r,p),inverse(G,p),p)
    U=[u0]
    while len(U)<n:
        h=min(2*len(U),n)
        U+=[0]*(h-len(U))
        X,dX=x_with_derivative(U,p)
        U=sub(U,poly_mul(sub(X,target[:h],p),inverse(dX,p),p),p)
    assert x_with_derivative(U,p)[0]==target
    W=poly_mul(poly_mul([(i+1)*S[i+1]%p for i in range(K+1)],
               inverse(sub(one,S[:n],p),p),p),power(S[1:],-K-1,p),p)
    H=power(poly_mul(lam(n,p,1),inverse(variable_theta(U,1,1,n,p),p),p),d,p)
    H=poly_mul(H,power(G,(d-1)//2,p),p)
    answer=0
    for b in divisors(d):
        a=d//b
        nb=b*K+1
        common=poly_mul(H,power(U,(d-a)//2,p),p)
        factor=scale(variable_theta(power(U,a,p),a,b,nb,p),pow(a,-1,p),p)
        factor=poly_mul(factor,inverse(lam(nb,p,a),p),p)
        term=poly_mul(proj[b],factor,p)[::b]
        answer=(answer+b*poly_mul(poly_mul(term,W,p),common,p)[K])%p
    return answer

def projector():
    p,d=691,15
    A,B,subs=actual_kernels(p,d)
    target_lambda=(2-17*pow(15,-1,p))%p
    target=((-48*A*target_lambda**4)%p,(-864*B*target_lambda**6)%p)
    assert target in subs.values()
    c=next(i for i in range(1,p) if len({(u+i*v)%p for u,v in subs.values()})==len(subs))
    T=(target[0]+c*target[1])%p
    markers=[(u+c*v)%p for u,v in subs.values()]
    h=len(markers)
    K=6*h+d+1
    S,G=family(K+2,p,A,B)
    G=G[:K+1]
    W=poly_mul(poly_mul([(i+1)*S[i+1]%p for i in range(K+1)],
               inverse(sub(constant(K+1),S[:K+1],p),p),p),power(S[1:],-K-1,p),p)
    sums=[0]*(h+1)
    branch={}
    for b in divisors(d):
        a=d//b
        n=b*K+1
        Gamma=scale(expand(G,b,n),a*a,p)
        Z=add(poly_mul(power(Gamma,2,p),tate(n,4,p,a),p),
              scale(poly_mul(power(Gamma,3,p),tate(n,6,p,a),p),c,p),p)
        branch[b]=Z
        z=constant(n)
        for j in range(h+1):
            sums[j]=(sums[j]+b*sum(x*y for x,y in zip(z[::b],W[::-1])))%p
            z=poly_mul(z,Z,p)
    assert sums==[sum(pow(z,j,p) for z in markers)%p for j in range(h+1)]
    e=[1]
    for k in range(1,h+1):
        e.append(sum((-1)**(i-1)*sums[i]*e[k-i] for i in range(1,k+1))*pow(k,-1,p)%p)
    f=[e[h-i]*(-1)**(h-i)%p for i in range(h+1)]
    assert all(evaluate(f,z,p)==0 for z in markers)
    g=[0]*h
    z=0
    for i in range(h,0,-1):
        g[i-1]=(f[i]+z)%p
        z=g[i-1]*T%p
    assert not (f[0]+z)%p
    g=scale(g,pow(evaluate(g,T,p),-1,p),p)
    assert [evaluate(g,z,p) for z in markers]==[int(z==T) for z in markers]
    proj={}
    for b,Z in branch.items():
        z=[0]*len(Z)
        for v in reversed(g):
            z=poly_mul(z,Z,p)
            z[0]=(z[0]+v)%p
        proj[b]=z
    kernel=next(k for k,v in subs.items() if v==target)
    xx=next(x for x in range(p) if x not in kernel and pow(x**3+A*x+B,(p-1)//2,p)==1)
    for x in (xx,kernel[0]):
        expected=1
        for w in kernel: expected=expected*(x-w)%p
        actual=kernel_at(x,S,G,d,p,proj)
        assert actual==expected,(x,actual,expected)
        print("  projected degree-7 kernel at x =",x,"value",actual)
    print("X0(15): p=691, curve coefficients",A,B,"S-residue length",K,
          "sheets",h,"target",target,"separator coefficient",c)
    stats["actual_sheet_values"]+=h
    stats["cusp_power_sums"]+=len(sums)


def elementary(n,h,c,p):
    if h<0 or h>n: return 0
    z=pow(c,h*(h-1)//2,p)
    for i in range(h):
        z=z*(1-pow(c,n-i,p))*pow(1-pow(c,i+1,p),-1,p)%p
    return z


def omitted(N,k,c,p):
    # [x^k] of prod_(i != j)(x-c^i), sequential in j.
    h=N-1-k
    e=elementary(N,h,c,p)
    a=pow(c,h,p)*elementary(N-1,h,c,p)%p
    for j in range(N):
        yield (-1)**h*a%p
        if j==N-1: break
        J=pow(c,N-j-1,p)
        J2=pow(c,h-1-j,p)
        a=((pow(c,h,p)-J2)*a+(J2-J)*e)*pow(1-J,-1,p)%p


def full_node_polynomial(N,c,p):
    # Explicit array as a reference only.
    P=[1]
    for i in range(N):
        u=pow(c,i,p)
        P=[(a-u*b)%p for a,b in zip([0]+P,P+[0])]
    return P


def quotient(P,z,p):
    a=0
    t=[]
    for v in P[:-1]:
        a=(a-v)*pow(z,-1,p)%p
        t.append(a)
    assert t[-1]==P[-1]
    return t


def coefficient_tables(N,c,p):
    P=full_node_polynomial(N,c,p)
    assert P==[(-1)**(N-i)*elementary(N,N-i,c,p)%p for i in range(N+1)]
    q=[quotient(P,pow(c,j,p),p) for j in range(N)]
    for h in range(N):
        assert list(omitted(N,h,c,p))==[z[h] for z in q]
        stats["lagrange_omissions"]+=N
    return P,q,[pow(evaluate(z,pow(c,j,p),p),-1,p) for j,z in enumerate(q)]


def low_probe(P,q,k,z,c,p):
    g=evaluate(P[:k+1],z,p)
    for j,v in enumerate(omitted(len(q),k,c,p)):
        x=pow(c,j,p)
        target=evaluate(q[j][:k+1],z,p)
        if gcd(z-x,p)==1:
            assert (g+pow(z,k+1,p)*v)*pow(z-x,-1,p)%p==target
            stats["low_probes"]+=1
        else:
            assert evaluate(quotient(P,x,p)[:k+1],z,p)==target
            stats["singular_node_differences"]+=1


def tape_checks():
    rng=Random(2307)
    c=3
    for p in (257,257**3):
        assert pow(c,128,257)!=1
        for Nq,Na,K,batch in [(8,13,5,2),(11,25,8,4),(18,37,14,7)]:
            A=[rng.randrange(p) for _ in range(Na)]
            Q=[rng.randrange(p) for _ in range(Nq)]
            Ap,aq,ad=coefficient_tables(Na,c,p)
            Qp,qq,qd=coefficient_tables(Nq,c,p)
            for z in (0,1,c,c+257,59):
                low_probe(Ap,aq,K,z,c,p)
            true=sum(A[i]*Q[K-i] for i in range(K+1))%p
            v=0
            for start in range(0,Nq,batch):
                data=[(j,evaluate(Q,pow(c,j,p),p)*qd[j]%p) for j in range(start,min(start+batch,Nq))]
                for i in range(Na):
                    y=pow(c,i,p)
                    lead=evaluate(A,y,p)*ad[i]%p
                    for j,w in data:
                        x=pow(c,j,p)
                        # Two quotient-coefficient streams, one going backwards.
                        ax=aq[i][K]
                        qx=0
                        dot=0
                        for h in range(K+1):
                            qx=(qx-Qp[h])*pow(x,-1,p)%p
                            dot=(dot+ax*qx)%p
                            ax=(Ap[K-h]+y*ax)%p
                        v=(v+lead*w*dot)%p
                        stats["grid_pairs"]+=1
            assert v==true



def lagrange_denoms(N,c,p):
    d=1
    for i in range(1,N): d=d*(1-pow(c,i,p))%p
    for j in range(N):
        yield pow(d,-1,p)
        if j<N-1:
            d=(-d*pow(c,N-2-j,p)*(1-pow(c,j+1,p))*pow(1-pow(c,N-1-j,p),-1,p))%p


def geom(x,k,p):
    # sum of powers 0 through k, valid at x=1.
    a,b=1,0
    c,d=x,1
    m=k+1
    while m:
        if m%2: a,b=a*c%p,(b+a*d)%p
        c,d=c*c%p,(d+c*d)%p
        m//=2
    return b


def one_implicit():
    p=1000003
    A,B=427,312
    c=2
    for K in (4,7):
        L=K+3
        S,G=family(L+1,p,A,B)
        Ct4,Ct6=tate(L+1,4,p),tate(L+1,6,p)
        h=K//2
        Nt=1+(18+L)+K*(12+L)+(h+1)*(37+3*L)
        Nu=1+h+6+4*K+12*(h+1)
        assert len(set(pow(c,j,p) for j in range(Nt)))==Nt
        Z=157
        polyk=[((-1)**(Nt-i)*elementary(Nt,Nt-i,c,p))%p for i in range(K+1)]
        val=evaluate(polyk,Z,p)
        U=[(pow(c,i,p),u*v*pow(c,i*h,p)%p) for i,(u,v) in
           enumerate(zip(omitted(Nu,h,c,p),lagrange_denoms(Nu,c,p)))]
        assert all((Z-pow(c,i,p))%p for i in range(Nt))
        C41=-4-48*A
        C61=6+72*A-864
        C62=-30-288*A-1728*(B-1)
        F0=3*C41+2*C61
        F1=3*((2*C41*C41+12)*S[1]-1008*C41)-2*((C61*C61-C62)*S[1]-720*C61)
        P0=pow(F0,-1,p)
        P1=-F1*P0*P0%p
        total=0
        for i,(o,d) in enumerate(zip(omitted(Nt,K,c,p),lagrange_denoms(Nt,c,p))):
            t=pow(c,i,p)
            wt=(val+pow(Z,K+1,p)*o)*pow(Z-t,-1,p)*d%p
            c4,c6=evaluate(Ct4,t,p),evaluate(Ct6,t,p)
            s0=evaluate(S[:4],t,p)
            P=(P0+P1*t)%p
            t2=t*t%p
            pdiv=P*pow(t2,-1,p)%p
            tmp=0
            for u,wu in U:
                x=(s0+t2*u)%p
                a=1-x
                v=(a**4-48*A*x)%p
                w=(-a**6+72*A*x*a*a-864*(x+(B-1)*x*x))%p
                dv=(-4*a**3-48*A)%p
                dw=(6*a**5+72*A*a*(a-2*x)-864*(1+2*(B-1)*x))%p
                F=(v**3*c6*c6-w*w*c4**3)%p
                Fs=(3*v*v*dv*c6*c6-2*w*dw*c4**3)%p
                phi=(u-pdiv*F)%p
                J=-w*c4*geom((1+v*c6)%p,K,p)%p
                tmp=(tmp+wu*J*P*Fs*geom(phi*pow(u,-1,p)%p,h,p))%p
                stats["scalar_ct_nodes"]+=1
            total=(total+wt*tmp)%p
        expected=evaluate(G[:K+1],Z,p)
        assert total==expected,(K,total,expected)
        print("  one-variable CT",K,(Nt,Nu),"value",total)

def main():
    assert __debug__
    sieve()
    cusp_products()
    projector()
    tape_checks()
    one_implicit()
    print("PASS",dict(stats))


if __name__=="__main__": main()
