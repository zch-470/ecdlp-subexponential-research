"""Tiny exact tests of the composite reconstruction, independent of theta evaluation.

Inputs are synthetic hyperplanes and small norm representations. No discrete-log solver.
Run with Python 3.10+ and assertions enabled.
"""
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod, comb
from fractions import Fraction
from collections import Counter

stats = Counter()


def norm(v):
    return sum(a*a for a in v)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def representations(N):
    # Test fixture only. The paper reduction calls a verified four-square oracle.
    pairs = {}
    for i in range(isqrt(N)+1):
        for j in range(i+1):
            v=i*i+j*j
            if v<=N: pairs.setdefault(v,[]).append((i,j))
    for v, pairs0 in pairs.items():
        for a,b in pairs0:
            for c,d in pairs.get(N-v,[]):
                if b>=c: yield a,b,c,d


def combine(u,v,A,B):
    """Conic mod u,v, not necessarily coprime. Return one mod uv."""
    n=u*v
    c=v
    while (g:=gcd(u,c))>1:
        c//=g
    w=n//c
    assert gcd(w,c)==1 and w%u==0
    a,b=A
    s=u
    while s<w:
        t=gcd(s*s,w)
        assert t>s
        # Newton scale by 1 + (norm + 1)/2
        factor=(1+(1+a*a+b*b)*pow(2,-1,t))%t
        a,b=a*factor%t,b*factor%t
        assert (a*a+b*b+1)%t==0
        s=t
        stats['lifts']+=1
    if c==1: return a,b
    stats['crt']+=1
    return tuple(z+w*((y-z)*pow(w,-1,c)%c) for z,y in zip((a,b),B))


@lru_cache(None)
def conic(N):
    return from_norm(N,next(representations(N)))


def from_norm(N,v):
    assert N>1 and N%2 and norm(v)==N
    for i,j in combinations(range(4),2):
        a,b=v[i],v[j]
        s=a*a+b*b
        if not (0<s<N): continue
        g=gcd(N,s)
        if g==1:
            c,d=(z for l,z in enumerate(v) if l not in (i,j))
            inv=pow(s,-1,N)
            result=((a*c+b*d)*inv%N,(a*d-b*c)*inv%N)
            stats['direct']+=1
        else:
            result=combine(g,N//g,conic(g),conic(N//g))
            stats['split']+=1
        break
    else:
        g=isqrt(N)
        assert g*g==N
        result=combine(g,g,conic(g),conic(g))
        stats['square']+=1
    assert (norm(result)+1)%N==0
    return result


def plane(M):
    a,b=conic(M)
    half=pow(2,-1,M)
    E=((1,0,a,b),(0,1,-b,a))
    D=tuple(tuple(half*x%M for x in v) for v in ((1,0,-a,-b),(0,1,b,-a)))
    for i,j in product(range(2), repeat=2):
        assert dot(E[i],D[j])%M==int(i==j)
        assert dot(E[i],E[j])%M==dot(D[i],D[j])%M==0
    return E,D


def basis(m,M,x):
    E,D=plane(M)
    u,v=[tuple((a+sgn*x*b)%m for a,b in zip(E[i],D[1-i])) for i,sgn in enumerate((1,-1))]
    # Enumerate lattice unit vectors only on toy data, never in the reconstruction algorithm.
    rows=[]
    for a in range(isqrt(m)+1):
        for b in range(-isqrt(m-a*a),isqrt(m-a*a)+1):
            rem=m-a*a-b*b
            for c in range(-isqrt(rem),isqrt(rem)+1):
                d=isqrt(rem-c*c)
                if d*d+c*c!=rem: continue
                for z in {d,-d}:
                    w=a,b,c,z
                    if next(t for t in w if t)<0: continue
                    if dot(w,u)%m==dot(w,v)%m==0: rows.append(w)
    assert len(rows)==4 and all(gcd(*w)==1 for w in rows)
    assert all(dot(a,b)==0 for a,b in combinations(rows,2))
    return rows


def invariant(rows,mod):
    # Sparse monomial order Y,z0,z1,z2,z3. Norm comes from each projective normal.
    F={(0,0,0,0,0):1}
    normals=[]
    for row in rows:
        w=tuple(a*pow(next(i for i in row if i%mod),-1,mod)%mod for a in row)
        normals.append(w)
    for w in sorted(normals):
        inv=pow(norm(w),-1,mod)
        G=Counter()
        for k,v in F.items():
            G[(k[0]+1,)+k[1:]]+=v
            for i,j in product(range(4),repeat=2):
                e=list(k)
                e[i+1]+=1
                e[j+1]+=1
                G[tuple(e)]-=v*w[i]*w[j]*inv
        F={k:v%mod for k,v in G.items()}
    return F


def rr(a,N,H,D):
    """Rational reconstruction by extended Euclid."""
    assert N>2*H*D
    r,s=N,a
    u,v=0,1
    while s>H:
        t=r//s
        r,s=s,r-t*s
        u,v=v,u-t*v
    f=Fraction(s,v)
    assert f.denominator<=D and (a*f.denominator-f.numerator)%N==0
    return f


def bezout(a,b):
    if b==0: return (1,0,a)
    x,y,d=bezout(b,a%b)
    return y,x-a//b*y,d


def recover(M,probes):
    F={}
    signed={}
    N=1
    for prime,G in probes:
        assert gcd(prime,N*M)==1
        for k,v in G.items():
            a=F.get(k,0)
            F[k]=a+N*((v-a)*pow(N,-1,prime)%prime)
            b=signed.get(k,0)
            signed[k]=b+N*((v*M**(4-k[0])-b)*pow(N,-1,prime)%prime)
        N*=prime
    H=(5*M)**4
    f={k:rr(v,N,H,M**4) for k,v in F.items()}
    den=lcm(*(v.denominator for k,v in f.items() if k[0]==0))
    m=isqrt(isqrt(den))
    assert m**4==den and m>1 and M%m==0
    signed={k:v-N if 2*v>N else v for k,v in signed.items()}
    content=gcd(*(v for k,v in signed.items() if not k[0]))
    c=isqrt(isqrt(content))
    assert content==c**4 and m*c==M
    assert all(v*M**(4-k[0])==signed[k] for k,v in f.items())
    e,d=plane(M)
    # Restore the monic invariant term by term, not by multiplying by m^4 globally.
    G=Counter()
    for (power,*z),v in f.items():
        w,rem=divmod(signed[(power,*z)],c**(4-power))
        assert not rem and w==v*m**(4-power)
        coeff=[w]
        for a,b,t in zip(e[0],d[1],z):
            for _ in range(t):
                coeff=[(a*y+b*x)%m for x,y in zip([0]+coeff,coeff+[0])]
        for i,value in enumerate(coeff): G[power,i]+=value
    g,acc=m,0
    coefs=[]
    for h in range(1,5):
        c=G[4-h,2*h]%m
        coefs.append(c)
        a,b,g=bezout(g,2*h*c%m)
        acc=(a*acc-b*G[4-h,2*h-1])%m
    assert g==1
    for h,c in enumerate(coefs,1):
        assert all((G[4-h,j]-c*comb(2*h,j)*pow(-acc,2*h-j,m))%m==0 for j in range(2*h+1))
    stats['first_zero']+=int(coefs[0]==0)
    stats['no_single_unit']+=int(all(gcd(c,m)>1 for c in coefs))
    return m,acc


def check_grid(rows,r):
    # Reconstruct normals from a literal union of hyperplanes, no sign or row order supplied.
    def normed(w):
        return tuple(x*pow(next(t for t in w if t),-1,r)%r for x in w)
    points=[w for w in product(range(r),repeat=4) if any(w) and next(t for t in w if t)==1]
    good=[z for z in points if all(dot(w,z)%r for w in rows)]
    got={w for w in points if all(dot(w,z)%r for z in good)}
    assert got=={normed(tuple(t%r for t in w)) for w in rows}
    assert invariant(got,r)==invariant(rows,r)
    stats['literal_grid']+=1


def main():
    assert __debug__
    for M in range(3,502,2):
        for v in representations(M):
            from_norm(M,v)
            stats['four_square']+=1
    for m,M in [(5,25),(7,77),(11,605),(13,169),(25,175),(35,385),(49,245),
                (55,605),(65,325),(77,1001),(121,1331),(175,1225),(385,1925)]:
        primes=[]
        N=1
        for p in range(5,200):
            if M%p and all(p%i for i in range(2,isqrt(p)+1)):
                primes.append(p)
                N*=p
                if N>2*(5*M)**4*M**4: break
        for x in sorted({0,1,2,3,5,7,11,m//2,m-1}|(set(range(m)) if m<=35 else set())):
            x%=m
            rows=basis(m,M,x)
            if x==2 and m<=55: check_grid(rows,primes[0])
            got=recover(M,[(p,invariant(rows,p)) for p in primes])
            assert got==(m,x),(M,m,x,got)
            stats['recovered']+=1
    print(dict(stats))
    assert stats['lifts'] and stats['split'] and stats['square'] and stats['crt']
    assert stats['no_single_unit']>0 and stats['first_zero']==stats['recovered']
    print("PASS")

if __name__=='__main__': main()

