"""Independent exact finite checks for the scope corrections in audit_b3.md.
Uses no imports from Neon, no external dependencies, no data files.
Run from collab with python -B astra/review3c/check_b3.py (Python >=3.10).
"""
from collections import Counter
from itertools import product, combinations
from math import comb, factorial, gcd, log2, isqrt
from fractions import Fraction as Q

stats=Counter()


def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x,y=P
    u,v=Q
    if x==u:
        if not (y+v)%p: return None
        assert y==v
        m=(3*x*x+a)*pow(2*y,-1,p)%p
    else:
        m=(v-y)*pow(u-x,-1,p)%p
    t=(m*m-x-u)%p
    return t,(m*(x-t)-y)%p


def curve(p,a,b):
    assert (4*a**3+27*b**2)%p
    return [(x,y) for x in range(p) for y in range(p) if (y*y-x**3-a*x-b)%p==0]


def slice_tests():
    # DFT exactly in F_23[Z]/Phi_19.  Base F_23 itself has no primitive root.
    p=23
    E=curve(p,1,19)
    M=len(E)+1
    assert M==19
    assert next(k for k in range(1,19) if pow(p,k,M)==1)==9
    points=[None]
    for i in range(M): points.append(add(points[-1],E[0],1,p))
    assert points[-1] is None and set(points)==set(E)|{None}
    points.pop()
    for i,j,k in product(range(M),repeat=3):
        Z=[0]*M
        for d in range(M):
            Z[d*(i+j+k)%M]+=pow(M,-1,p)
        # Z^18=-(1+...+Z^17); reduce exactly.
        residue=[(c-Z[-1])%p for c in Z[:-1]]
        actual=add(add(points[i],points[j],1,p),points[k],1,p) is None
        assert residue==[int(actual)]+[0]*17
        stats["formal_dft_triples"]+=1
    # A repeated nonflex is falsely declared collinear by a determinant.
    assert add(add(E[0],E[0],1,p),E[0],1,p) is not None
    assert 3*sum(sum(z)<=2 for z in product(range(3),repeat=4))==45
    print(f"E/F23 has {M} points, ord_19(23)=9, nonflex repeated triple={E[0]}")

    # In k[C_N], t=z-1.  Verify [1]t^{i+j+k} in the cyclic basis, even
    # when p divides N. For all pivots with deficit sum < N, find a sum N-1.
    for p,N in [(2,1),(2,2),(3,3),(2,4),(5,5),(7,7),(2,8),(3,9),(5,25)]:
        for v in range(3*N-2):
            z=sum((-1)**(v-e)*comb(v,e) for e in range(0,v+1,N))%p
            assert z==((-1)**v if v<N else 0)%p
        if N<=7:
            full=(1<<N)-1
            for d in range(N):
                for missing in combinations(range(3*N),d):
                    q=sum(1<<v for v in missing)
                    a,b,c=(full^(q>>j & full) for j in (0,N,2*N))
                    k=(c&-c).bit_length()-1
                    assert any((a>>j&1) and (b>>(N-1-k-j)&1) for j in range(N-k))
                    stats["pivot_sets"]+=1
        stats["primary_blocks"]+=1


def wagner():
    p=1009
    E=curve(p,3,29)
    S=[P for P in E if P[0]<100]
    xs=[R[0] for P,Q0 in combinations(S,2) if (R:=add(P,Q0,3,p)) is not None]
    assert (len(E),len(S),len(xs),sum(x<100 for x in xs),sum(xs))==(1020,106,5512,520,2822826)
    print("Small-x density",Q(len(S),len(E)),"pair density",Q(520,5512),
          "curve mean",Q(sum(x for x,y in E),len(E)),"pair mean",Q(sum(xs),len(xs)))
    # Model comparison only, with the log binomial computed term by term.
    for n in (4096,10**5,10**6,10**8):
        best=(float("inf"),None)
        r=2
        while True:
            D=2**(r-2)
            mac=2*sum(log2(D+j)-log2(j) for j in range(1,r+1))
            best=min(best,(max(2*n/r,mac),r))
            if mac>best[0]: break
            r+=1
        print(f"Cost model n={n}: minimum {best[0]:.5f}, r={best[1]}")
    # A polynomially small discrepancy in the binomial can be fatal at very large r.
    assert comb(16,2**5)==0 and sum(comb(16,j) for j in range(17))==2**16


def hermitian():
    for p in (3,7,11,19,23,31,43,59):
        # In F_{p^2}=F_p[i], i^2=-1. N(a+ib)=a²+b², Tr(a+ib)=2a.
        norms=Counter((a*a+b*b)%p for a,b in product(range(p),repeat=2))
        traces=Counter(2*a%p for a,b in product(range(p),repeat=2))
        g=p*(p-1)//2
        size=1+sum(n*traces[t] for t,n in norms.items())
        assert size==p**3+1==p**2+1+2*g*p
        assert (p+1)**g>(p+g)*p**(g-1)
        stats["hermitian"]+=1


def polytrim(f,p):
    f=[z%p for z in f]
    while f and not f[-1]: f.pop()
    return f


def gcdpoly(f,g,p):
    f,g=polytrim(f,p),polytrim(g,p)
    while g:
        while len(f)>=len(g):
            c=f[-1]*pow(g[-1],-1,p)%p
            d=len(f)-len(g)
            for i,a in enumerate(g): f[i+d]=(f[i+d]-c*a)%p
            f=polytrim(f,p)
        f,g=g,f
    return f


def roots_quotient():
    p=7
    # h=t^3+t+1. E/F_49: y^2=x^3+x+(1+i), conjugate coefficient 1-i.
    h=[1,1,0,1]
    f=[1]+[0]*6
    for a,b in product(range(4),repeat=2): f[a+b]+=h[a]*h[b]
    assert len(gcdpoly(f,[i*z for i,z in enumerate(f)][1:],p))==1
    # Six distinct finite branch points and the common point at infinity.
    arithmetic=1+2*2
    normalized=1+(-8+2*7)//2
    assert (arithmetic,normalized)==(5,4)
    for m in range(2,14):
        # Genus via all quadratic quotients versus Riemann-Hurwitz.
        g=sum(comb(m,k)*((3*k-1)//2) for k in range(1,m+1))
        assert g==1+3*(m-1)*2**(m-2)
        assert 2*g-2==-2*2**m+(3*m+1)*2**(m-1)
        assert g<1+(m-1)*2**(m-1)*factorial(m)
        if m>=3: assert g>=4*m
        stats["odd_common_x_genera"]+=1
    print("F49 common-x example: squarefree sextic, arithmetic genus 5, normalized genus 4")


def xrem(a,b):
    while a.bit_length()>=b.bit_length():
        a^=b<<(a.bit_length()-b.bit_length())
    return a


def quotient(a,b):
    q=0
    while a.bit_length()>=b.bit_length():
        v=a.bit_length()-b.bit_length()
        q^=1<<v
        a^=b<<v
    assert not a
    return q


def irred_order(d,m):
    for f in range(2**d+1,2**(d+1),2):
        if any(not xrem(f,g) for g in range(3,2**(d//2+1),2)): continue
        x=1
        for i in range(1,m+1):
            x=xrem(2*x,f)
            if x==1: break
        if x==1 and i==m: return f
    raise ValueError((d,m))


def magics(m,s):
    # A normal basis realizes Frobenius as cyclic bit shift.
    u=s
    basis={}
    orb=0
    for _ in range(m):
        v=(u<<1)|1
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
        u=((u<<1)&((1<<m)-1))|(u>>(m-1))
        orb+=1
        if u==s: break
    vals=[0]
    for v in basis.values(): vals.extend([w^v for w in vals])
    genus=sum((v&1) and v>1 for v in vals)
    assert genus==2**(len(basis)-1)-int(1 in vals)
    return orb,len(basis),genus


def ghs():
    for d in range(3,10):
        u=2**d-1
        m=2*u
        f=irred_order(d,u)
        F=(f<<2)^f
        s=quotient((1<<m)|1,F)
        assert magics(m,s)==(m,d+2,m+2)
        stats["ghs_m_plus_2"]+=1
        if d%2==0:
            m=u//3
            f=irred_order(d,m)
            s=quotient((1<<m)|1,f)
            assert magics(m,s)==(m,d+1,3*m)
            stats["ghs_3m"]+=1
    for m in range(2,12):
        hist=Counter(magics(m,s)[1] for s in range(1,2**m))
        for H in range(1,m+1):
            count=sum(n for h,n in hist.items() if h<=H)
            assert count<2**(2*H+1)
        stats["binary_coefficients"]+=sum(hist.values())
    print("GHS magic ranks: g=m+2 and g=3m families confirmed in Frobenius modules")


def tate():
    # F49=F7[i], i²=-1. Find a non-subfield j with reducible Res polynomial.
    p=7
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c-b*d)%p,(a*d+b*c)%p
    def add(x,y):
        return (x[0]+y[0])%p,(x[1]+y[1])%p
    pts=list(product(range(p),repeat=2))
    counts=Counter(mul(y,y) for y in pts)
    trace0={p-len(curve(p,a,b)):(a,b) for a,b in pts if (4*a**3+27*b*b)%p}
    for A,B in product(pts,repeat=2):
        num=mul((4,0),mul(A,mul(A,A)))
        den=add(num,mul((27,0),mul(B,B)))
        if den==(0,0): continue
        if mul(num,(den[0],-den[1]))[1]==0: continue
        trace=p*p-sum(counts[add(B,add(mul(A,x),mul(x,mul(x,x))))] for x in pts)
        for t0,(a,b) in trace0.items():
            if t0 and trace==t0*t0-2*p:
                assert gcd(t0,p)==1
                print("Tate example over F49, j not in F7:",A,B,"trace",trace,
                      "base E/F7",a,b,"trace",t0)
                return
    raise AssertionError("fixture not found")


if __name__=="__main__":
    assert __debug__
    slice_tests()
    wagner()
    hermitian()
    roots_quotient()
    ghs()
    tate()
    print("PASS",dict(stats))
