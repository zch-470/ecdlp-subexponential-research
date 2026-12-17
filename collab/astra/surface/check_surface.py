"""#016: small exact Hermitian pilots. No deployed parameters or analytic summation."""
from math import isqrt,gcd
from functools import cache
from itertools import product
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'coupling'))
from check_masks import Field,Curve
stats=Counter()
zero,one=(0,0),(1,0)

def mul(a,b):
    u,v=a
    x,y=b
    return (u*x-v*y,u*y+v*x+T*v*y)

def bar(a):
    u,v=a
    return u+T*v,-v

def neg(a):return (-a[0],-a[1])
def norm(a):return mul(a,bar(a))[0]
def at(a,root,r):return (a[0]+root*a[1])%r
def scalar(c,a):return c*a[0],c*a[1]
def mod(c,s):return c[0]%s,c[1]%s

@cache
def vectors(r,t):
    lim=isqrt(2*r)+2
    v=[[] for _ in range(r+1)]
    for a in product(range(-lim,lim+1),repeat=2):
        n=norm(a)
        if n<=r: v[n].append(a)
    return v

def rays(r,lam,x):
    v=vectors(r,T)
    units=v[1]
    rows=set()
    for j in range(r+1):
        for a,b in product(v[j],v[r-j]):
            if (at(a,lam,r)+x*at(b,lam,r))%r:continue
            if (x*at(a,T-lam,r)-at(b,T-lam,r))%r:continue
            rows.add(min((mul(c,a),mul(c,b)) for c in units))
    assert len(rows)==2,(r,x,lam,rows)
    (a,b),other=sorted(rows)
    assert min((mul(c,neg(bar(b))),mul(c,bar(a))) for c in units)==other
    return sorted(rows)

def sym2(a,b,c,d):
    v=mul(a,d)
    u=mul(b,c)
    return (mul(a,c),(v[0]+u[0],v[1]+u[1]),mul(b,d))

def probe(rows,M,s):
    # Independent rescaling of the two projective normals in O/s.
    (a,b),(c,d)=rows
    S=(3,2)
    U=(4,1)
    assert norm(S)%s and norm(U)%s
    a,b,c,d=[mod(z,s) for z in (mul(S,a),mul(S,b),mul(U,c),mul(U,d))]
    den=(norm(a)+norm(b))*(norm(c)+norm(d))
    weight=M*M*pow(den,-1,s)%s
    h=sym2(a,b,c,d)
    return [mod(scalar(weight,mul(x,bar(y))),s) for x,y in product(h,repeat=2)]

def reconstruct(rows,M):
    # CRT on the nine coefficients, real and imaginary parts independently.
    G=[0]*18
    L=1
    for s in (11,23,47,59,71,83,107,131,167,179,191):
        if M%s==0 or norm((4,1))%s==0:continue
        residues=[x for v in probe(rows,M,s) for x in v]
        G=[a+L*((b-a)*pow(L,-1,s)%s) for a,b in zip(G,residues)]
        L*=s
        if L>16*M*M:break
    assert L>16*M*M
    G=[z-L if 2*z>L else z for z in G]
    return G

def trial(r,lam,x,M):
    rows=rays(r,lam,x)
    G=reconstruct(rows,M)
    c=M//r
    assert all(v%(c*c)==0 for v in G)
    if x==1:
        assert gcd(*G)==c*c
        stats["order"]+=1
        assert (isqrt(gcd(*G))==M//r)
    def cf(i):
        return at((G[6*i]//(c*c),G[6*i+1]//(c*c)),lam,r)
    a,b,d=cf(0),cf(1),cf(2)
    assert (b+2*d*x)%r==(a-d*x*x)%r==0
    g=gcd(d,r)
    if g==1:
        assert -b*pow(2*d,-1,r)%r==x
        stats["linear"]+=1
    else:
        # A square coefficient may vanish modulo a prime power even if the
        # common integer content only sees part of the prime power.
        D=gcd(*(v//(c*c) for v in G))
        assert isqrt(D)**2==D and r%isqrt(D)==0
        g=isqrt(D)
        assert 1<g<r or x==0,(r,lam,x,g,rows,G)
        if x:
            stats["split"]+=1
            if stats["split"]<=3: print("split",r,x,g,rows)
        else:stats["axis"]+=1

def gamma_cases():
    # Check the orientation via the differential and by comparing B and alpha B.
    for p,a,b in [(13,2,0),(37,5,0),(19,0,2),(31,0,3),(61,0,2),(73,1,0)]:
        global T
        T=0 if a else -1
        C=Curve(Field(p,[0]),a,b)
        N=len(C.pts)
        t=p+1-N
        D=4-T*T
        f=isqrt((4*p-t*t)//D)
        assert D*f*f==4*p-t*t
        A=(t-T*f)//2
        u=-A*pow(f,-1,p)%p
        assert (u*u-T*u+1)%p==0
        for P in C.pts[1:]:
            L=C.multiples(P)
            r=len(L)
            if r<5 or gcd(6*f,r)!=1: continue
            lam=(1-A)*pow(f,-1,r)%r
            assert (lam*lam-T*lam+1)%r==0
            x,y=P
            assert L[lam]==(x*pow(u,-2,p)%p,y*pow(u,-3,p)%p)
            if T==0: assert ((2*lam)**2+1)%r!=0
            # Extend the net through the period using Ward at r+1,r+2.
            W=[0,1,2*y%p]
            for j in range(2,r):
                W.append((x-L[j][0])*W[j]**2*pow(W[j-1],-1,p)%p)
            for m in (r+1,r+2):
                j=(m+1)//2 if m%2 else m//2+1
                k=m-j
                W.append((W[j+1]*W[j-1]*W[k]**2-W[k+1]*W[k-1]*W[j]**2)*pow(W[j-k],-1,p)%p)
            z=lam*lam-1
            h=pow(r+2,-1,r+4)
            gamma_r=pow(pow(W[r+1],-1,p),h,p)*pow(W[2]*pow(W[r+2],-1,p),(1-(r+2)*h)//(r+4),p)%p
            v=pow(z,-1,r)
            gamma=pow(u*pow(W[lam],-1,p),v,p)*pow(gamma_r,(1-v*z)//r,p)%p
            assert pow(gamma,r,p)==gamma_r
            F=[pow(gamma,j*j,p)*W[j]%p for j in range(r)]
            assert all(F[lam*j%r]==u*F[j]%p for j in range(r))
            stats["gamma"]+=1

def main():
    global T
    assert __debug__
    for T,rs in [(0,[5,13,17,25,65,85,125]),(-1,[7,13,19,49,91,133])]:
        for r in rs:
            for lam in range(r):
                if (lam*lam-T*lam+1)%r:continue
                for x in sorted(set([0,1,2,r-1,*range(0,r,3)])):
                    trial(r,lam,x,r*r)
    gamma_cases()
    print(dict(stats))
    assert stats["split"] and stats["gamma"] and stats["order"]
    print('PASS')
if __name__=='__main__': main()
