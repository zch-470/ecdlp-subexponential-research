"""Exact finite audits of genus-8 changes, excluding the analytic theta theorem.
Pure Python 3.10+ with assertions enabled. All groups and inputs are synthetic.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product, combinations, permutations
from math import comb, factorial, gcd, isqrt, prod
from random import Random

G, N = 8, 4
stats = Counter()
rng = Random(81745)


def dot(a,b):
    return sum(i*j for i,j in zip(a,b,strict=True))


def sq(a):
    return dot(a,a)


def unit(i,g=G):
    return tuple(int(i==j) for j in range(g))


def pencil(M,x,D,r):
    """D norm supplied via four squares, r^2=-D. Use two hyperbolic pairs."""
    assert M%2 and (r*r+D)%M==0 and gcd(r,M)==1
    bound = isqrt(D)+1
    a,b,c,d=next(v for v in product(range(bound),repeat=4) if sq(v)==D)
    q = ((a,-b,-c,-d),(b,a,-d,c),(c,d,a,-b),(d,-c,b,a))
    q = [tuple(v*pow(r,-1,M)%M for v in row) for row in q]
    e = [unit(i,4)+q[i] for i in range(4)]
    h = [tuple(z*pow(2,-1,M)%M for z in unit(i,4)+tuple(-v for v in q[i]))
         for i in range(4)]
    # delta_i indexed i xor 1 with alternating signs.
    f = [tuple((-1 if i%2 else 1)*v%M for v in h[i^1]) for i in range(4)]
    u = [tuple((a+x*b)%M for a,b in zip(A,B)) for A,B in zip(e,f)]
    for i,j in product(range(4),repeat=2):
        assert dot(e[i],h[j])%M==int(i==j)
        assert dot(e[i],e[j])%M==dot(h[i],h[j])%M==dot(u[i],u[j])%M==0
    for _ in range(7):
        t = [rng.randrange(-M,M) for _ in range(4)]
        a = tuple(dot(t,v) for v in zip(*e))
        b = tuple(dot(t,v) for v in zip(*f))
        assert sq(a)%M==sq(b)%M==dot(a,b)%M==0
        stats["mixed"]+=1
    return e,f,u


@cache
def ball4(m):
    ans=[]
    for a in range(-isqrt(m),isqrt(m)+1):
        r=m-a*a
        for b in range(-isqrt(r),isqrt(r)+1):
            s=r-b*b
            for c in range(-isqrt(s),isqrt(s)+1):
                t=s-c*c
                for d in range(-isqrt(t),isqrt(t)+1):
                    ans.append((a,b,c,d))
    return ans


def rows_small(m,u):
    # Enumeration only builds toy fixtures. No use in the asymptotic algorithm.
    first,second=[tuple(a[:4] for a in u),tuple(a[4:] for a in u)]
    bins=defaultdict(list)
    for w in ball4(m):
        bins[(sq(w),)+tuple(dot(w,v)%m for v in first)].append(w)
    rows=[]
    for w in ball4(m):
        for q in bins.get((m-sq(w),)+tuple(-dot(w,v)%m for v in second),()):
            row=q+w
            if next(v for v in row if v)>0:
                rows.append(row)
    assert len(rows)==G
    assert all(sq(row)==m and gcd(*row)==1 for row in rows)
    assert all(dot(x,y)==0 for x,y in combinations(rows,2))
    assert all(all(dot(row,v)%m==0 for v in u) for row in rows)
    stats["frames"]+=1
    return rows


def roots_product(values,p=None):
    # Coefficients in descending order.
    f=[1]
    for a in values:
        f=[u-a*v for u,v in zip(f+[0],[0]+f)]
        if p:
            f=[x%p for x in f]
    return f


def direction(a,p):
    return tuple(pow(a,i,p) for i in range(G))


def normals(p,oracle):
    """Only sees boolean values of a hyperplane-union oracle."""
    assert p>252
    z=next(direction(a,p) for a in range(p) if not oracle(direction(a,p)))

    def line(d):
        roots=[t for t in range(1,p) if oracle(tuple((a+t*b)%p for a,b in zip(z,d)))]
        return [(-pow(t,-1,p))%p for t in roots]

    for a in range(p):
        d=direction(a,p)
        u=line(d)
        if len(u)==G:
            break
    else:
        raise AssertionError("direction choice")
    cols=[]
    for j in range(G):
        nodes,values=[0],[u]
        for s in range(1,p):
            v=line(tuple((a+s*int(k==j))%p for k,a in enumerate(d)))
            if len(v)==G:
                nodes.append(s); values.append(v)
                if len(nodes)==G+1:
                    break
        assert len(nodes)==G+1
        deriv=[]
        for s in nodes:
            den=prod((s-t)%p for t in nodes if t!=s)
            poly=roots_product([t for t in nodes if t!=s],p)
            deriv.append(poly[-2]*pow(den,-1,p)%p)
        col=[]
        for r in u:
            ds=sum(w*prod(r-t for t in v) for w,v in zip(deriv,values))%p
            dy=prod(r-t for t in u if t!=r)%p
            col.append(-ds*pow(dy,-1,p)%p)
        cols.append(col)
    return list(zip(*cols))


def exact_roots(poly,upper):
    """Integer roots, with multiplicities, for a known real-rooted polynomial."""
    h=len(poly)-1

    def greater(t):
        coeff=[]
        for j in range(h,-1,-1):
            c=sum(poly[h-i]*comb(i,j)*t**(i-j) for i in range(j,h+1))
            if c:
                coeff.append(c)
        return sum((a>0)!=(b>0) for a,b in zip(coeff,coeff[1:]))

    roots=[]
    stack=[(-1,upper,h,0)]
    while stack:
        lo,hi,left,right=stack.pop()
        if left==right:
            continue
        assert left>right
        if lo+1==hi:
            roots.extend([hi]*(left-right))
            continue
        mid=(lo+hi)//2
        count=greater(mid)
        stack.append((lo,mid,left,count))
        stack.append((mid,hi,count,right))
    assert roots_product(roots)==poly
    return roots


def recover(M,e,f,rows,literal=False):
    """Recover m,x by nine univariate CRTs without row or factor correspondence."""
    radix=2*isqrt(M)+3
    z=tuple(radix**i for i in range(G))
    directions=[unit(i) for i in range(G)]+[z]
    cutoff=2*(1+M*sq(z))**G
    modulus=1
    polys=[[0]*(G+1) for _ in directions]
    p=253
    while modulus<=cutoff:
        p+=2
        if M%p==0 or any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        if literal and modulus==1:
            def oracle(t):
                stats["grid_calls"]+=1
                return any(dot(a,t)%p==0 for a in rows)
            w=normals(p,oracle)
            assert all(sum(dot(a,b)%p!=0 for b in rows)==1 for a in w)
            assert len({next(j for j,b in enumerate(rows) if dot(a,b)%p) for a in w})==G
            stats["literal_grids"]+=1
        else:
            w=[]
            for row in rows:
                scale=rng.randrange(1,p)
                w.append(tuple(x*scale%p for x in row))
            rng.shuffle(w)
        for poly,t in zip(polys,directions):
            residues=roots_product([M*dot(a,t)**2*pow(sq(a),-1,p)%p for a in w],p)
            for j,b in enumerate(residues):
                poly[j]+=modulus*((b-poly[j])*pow(modulus,-1,p)%p)
        modulus*=p
    for poly in polys:
        for j,a in enumerate(poly):
            if a>modulus//2:
                poly[j]=a-modulus
    scales=[r for poly in polys[:-1] for r in exact_roots(poly,M)]
    c=gcd(*scales)
    assert M%c==0
    m=M//c
    decoded=[]
    for r in exact_roots(polys[-1],M*sq(z)):
        n=isqrt(r//c)
        assert n*n*c==r
        row=[]
        for _ in range(G):
            a=n%radix
            if a>radix//2:
                a-=radix
            row.append(a)
            n=(n-a)//radix
        assert n==0 and sq(row)==m
        decoded.append(tuple(row))
    assert all(r in rows or tuple(-v for v in r) in rows for r in decoded)
    # Solve M_rows e_0 + x M_rows f_0 = 0 modulo m over the full residue ring.
    g,acc=m,0
    for row in decoded:
        a=dot(row,f[0])%m
        b=-dot(row,e[0])%m
        x0,x1,y0,y1,r,s=1,0,0,1,g,a
        while s:
            k,r0=divmod(r,s)
            r,s=s,r0
            x0,x1=x1,x0-k*x1
            y0,y1=y1,y0-k*y1
        assert x0*g+y0*a==r
        acc=(x0*acc+y0*b)%m
        g=r
    assert g==1
    stats["univariate_crt"]+=len(polys)
    return m,acc


def branch_checks():
    b=N**G
    deg=factorial(G)*b
    A=12*G+1
    assert (b,deg,A)==(65536,2642411520,97)
    assert A-4*3*G>0 and 49-4*3*G<0
    # Distinct Segre supports from the 2-point support in each factor.
    codes=[(1<<v)|(1<<((v+1)%N)) for v in range(N)]
    keys={tuple(codes[v] for v in label) for label in product(range(N),repeat=G)}
    assert len(keys)==b
    stats["charts"]=len(keys)
    # Hyperplanes e_k(z)=e_k(1,...,8) cut precisely the permutations.
    # The Jacobian of (e_k) is Vandermonde up to sign.
    target=roots_product(range(1,G+1))
    vandermonde=prod(j-i for i,j in combinations(range(1,G+1),2))
    for z in permutations(range(1,G+1)):
        assert roots_product(z)==target
        assert abs(prod(j-i for i,j in combinations(z,2)))==vandermonde
        stats["Segre_solutions"]+=1
    for i,j in product(range(N),repeat=2):
        low=lambda m:m*m-(2*i+1)*m
        pair=lambda m:m*m-2*(i+j+1)*m
        assert [m for m in range(-9,10) if low(m)==-i*(i+1)]==[i,i+1]
        assert [m for m in range(-9,10) if pair(m)==-(i+j+1)**2]==[i+j+1]
    # The genus-eight Fourier lower bound on random signed, shifted, and
    # extremal data, with exact integer arithmetic.
    for _ in range(1600):
        count=rng.randrange(1,7)
        nu=[tuple(rng.randrange(4) for _ in range(G)) for _ in range(count)]
        w=[rng.randrange(7) for _ in nu]
        y=[sum((2*v+1)*a for v,a in zip(t,w)) for t in zip(*nu)]
        kap=[sum(z*(z+1) for z in v) for v in nu]
        terms=[k*(2*a*a-a*sum(w)) for k,a in zip(kap,w)]
        for i,j in combinations(range(count),2):
            terms.append(w[i]*w[j]*sum((a+b+1)**2 for a,b in zip(nu[i],nu[j])))
        B1,B2=max(map(abs,y)),sum(map(abs,terms))
        K0=rng.randrange(17)
        M=G*B1*B1//2+B2+1
        R2=(2*(G*B1*B1+2*(K0+B2)+G*(N-1)**2)+N*N-1)//(N*N)
        for m in [tuple(a//2 for a in y),tuple(rng.randrange(-90,91) for _ in y)]:
            E=sq(m)-dot(m,y)+sum(terms)
            assert 2*E>=sq(m)-G*B1*B1-2*B2 and E+M>0
            assert E>K0 or sq(tuple(v//N for v in m))<=R2
            stats["bounds"]+=1
            stats["poles"]+=int(E<0)
    assert stats["poles"]


def precision_checks():
    # Synthetic 4-level scaled sums incl. zero intermediate values.
    for p,L,m in [(2,5,5),(3,5,5),(2,15,3),(3,25,5)]:
        e=2
        a=1+4*e
        c=L//m
        true={u:rng.randrange(p**a) for u in product(range(m),repeat=4)}
        for k in range(m):
            true[(k,0,0,0)]=0
        cells={u:true[tuple(j%m for j in u)] for u in product(range(L),repeat=4)}
        for depth in range(4):
            source=cells
            cells={}
            for v in product(range(L),repeat=3-depth):
                s=sum(source[tuple(2*j%L for j in (t,)+v)] for t in range(L))
                # Exact common mass clearing with arbitrary extra common unit.
                unit=1+p
                lifted=(unit*p**e*s)%p**a
                assert lifted%p**e==0
                cells[v]=(lifted//(p**e)*pow(unit,-1,p**(a-e)))%p**(a-e)
            a-=e
        assert a==1 and cells[()]==c**4*sum(true.values())%p
        stats["stages"]+=4


def selector_checks():
    for p in (2,3):
        # For the actual huge degree f=T^delta-T, use the companion trace
        # of T^i, delta at i=0 and (delta-1)·[delta-1 divides i] otherwise.
        delta=factorial(G)*N**G
        assert delta%p==0
        for d in (6,12,delta):
            def tr(i):
                return d if i==0 else (d-1)*int(i%(d-1)==0)
            for i in (0,1,2,3,d-2,d-1,d,d+1,2*d-2,2*d-1):
                assert tr(i+d-1)-tr(i)==-int(i==0)
                stats["selector"]+=1
            if d==delta:
                continue
            # Direct companion traces over Z/(p^4); no separability assumption
            # away from a. If f(a) != 0, selection can fail: f=T², a=1,
            # g=(T²-1)/(T-1)=T+1 and h=T have tr(gh)=0, f'(a)h(a)=2.
            mod=p**4
            assert 0 != 2%mod
            for a in range(mod):
                # f=(T-a)g, g(a)=1. Coefficients ascending.
                g=[rng.randrange(mod) for _ in range(d-1)]+[1]
                g[0]=(1-sum(t*a**j for j,t in enumerate(g) if j))%mod
                f=[(v-a*w)%mod for v,w in zip([0]+g,g+[0])]
                assert f[-1]==1
                h=[rng.randrange(mod) for _ in range(2*d)]
                L=4*d+1
                # Compute tr(T^k) by the literal diagonal of multiplication.
                power=[1]+[0]*(d-1)
                diag=[0]*L
                for k in range(L+d):
                    for j,t in enumerate(power):
                        if 0<=k-j<L:
                            diag[k-j]=(diag[k-j]+t)%mod
                    power=[(x-power[-1]*y)%mod for x,y in zip([0]+power[:-1],f)]
                value=sum(diag[i+j]*x*y for i,x in enumerate(g) for j,y in enumerate(h))%mod
                assert value==sum(t*a**i for i,t in enumerate(h))%mod
                stats["selector"]+=1


def main():
    assert __debug__
    branch_checks()
    precision_checks()
    selector_checks()
    # Includes D=7 (not a sum of three squares) and proper annihilators.
    for m,c in [(3,1),(5,5),(7,7),(9,1),(11,1),(13,1),(17,3),(25,1),(35,5),(49,7),(55,1),(65,5),(77,1),(121,1)]:
        M=m*c
        D,r=next((D,r) for D in (7,15,23,31,39,1,2,3,5,6,10,11,13,14,19,29,30,41,43,47,59,71,79,83,89,95,103,119,127,143,M-1)
                 for r in range(1,M) if gcd(r,M)==1 and (r*r+D)%M==0)
        for x in sorted({0,1,m//2,m-1,rng.randrange(m)}):
            e,f,u=pencil(M,x,D,r)
            rows=rows_small(m,u)
            assert recover(M,e,f,rows,literal=(x==1))==(m,x)
            stats["D=7"]+=int(D==7)
    assert stats["D=7"] and stats["literal_grids"]
    for k,v in stats.items():
        print(k,v)
    print("PASS")


if __name__=="__main__":
    main()

