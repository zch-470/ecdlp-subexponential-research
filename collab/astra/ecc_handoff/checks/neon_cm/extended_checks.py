"""Small independent algebra checks for a read-only review. No imports from the reviewed script.

Use Python 3 with python-flint, then python3 -B extended_checks.py
"""
from itertools import combinations_with_replacement, product
from math import isqrt
from flint import fmpz_mat, fmpz_poly, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat


def short_shell(B, coeff, cutoff):
    # Enumerate small norm vectors directly over Z.
    radius = isqrt(cutoff)
    tables = [[0] * (cutoff + 1) for _ in range(B)]
    for v in product(range(-radius, radius + 1), repeat=len(coeff)):
        r = sum(z * z for z in v)
        if r <= cutoff:
            tables[sum(a * z for a, z in zip(coeff, v)) % B][r] += 1
    return tables


def independent_min(B, coeff, cutoff, cases):
    rows = short_shell(B, coeff, cutoff)
    a = coeff[1]
    for z in range(B):
        assert rows[z] == rows[a*z % B] == rows[-z % B]
    polys = [fmpz_poly(list(row)) for row in sorted(set(map(tuple, rows)))]
    for h, expected in cases:
        terms = []
        for ids in combinations_with_replacement(range(len(polys)), h):
            f = fmpz_poly([1])
            for index in ids:
                f = (f * polys[index]).truncate(cutoff + 1)
            terms.append([int(f[i]) for i in range(cutoff + 1)])
        def ranks(H):
            mat = [row[:H+1] for row in terms]
            return (fmpz_mat(mat).rank(), fmpz_mat([t+[1] for t in mat]).rank())
        if expected is not None:
            H = expected
            small = ranks(H-1)
            end = ranks(H)
        else:
            H = next((j for j in range(cutoff+1) if (rr := ranks(j))[0] == rr[1]), None)
            assert H is not None
            small, end = ranks(H-1), ranks(H)
        print('shell', B, coeff, h, 'orbits',len(polys),'H',H,'ranks H−1, H',small,end,flush=True)
        assert small[0]+1 == small[1] and end[0] == end[1]


def shell_cases():
    independent_min(17,[1,4],82,[(1,5), (3,31),(4,47),(5,64),(6,80)])
    independent_min(37,[1,6],245,[(3,163),(4,244)])
    for B, r, a, H, h_max in [(13,3,3,60,3),(19,3,7,80,3),(11,5,3,40,2)]:
        independent_min(B,[pow(a,j,B) for j in range(r)],H,
                        [(j,None) for j in range(1,h_max+1)])


def scalar_isometry():
    # Two integral cyclic blocks of orders 5 and 7 on a rank-twelve lattice.
    B, a = 319, 36
    assert a%11==3 and a%29==7
    assert next(j for j in range(1,36) if pow(a,j,B)==1)==35
    for k, p in ((5,11),(7,29)):
        for i in range(k):
            assert pow(a,(i+1)%k,p) == a*pow(a,i,p)%p
    assert len([j for j in range(1,36) if j%5 and j%7]) == 24
    print('isometry order 35, rank 12, totient 24',flush=True)


def cm_sign():
    # Tangent identities only, using two fixed small points and no order search.
    p, a, u, v = 97, 5, 4, 9
    i0 = u*pow(v,-1,p)%p
    assert i0 == 22 and i0**2%p == p-1
    assert sum(1 for x in range(p) for y in range(p)
               if (y*y-x**3-a*x)%p==0)+1==90
    assert u*u+v*v==p and 2*u==p+1-90
    assert (u-v*i0)%p == 0 and (u+v*i0)%p != 0
    for x,y,target_x,target_y in [(24,48,24,-48),(25,6,-25,22*6)]:
        assert (y*y-x**3-a*x)%p==0 and y%p
        lam = (3*x*x+a)*pow(2*y,-1,p)%p
        assert (lam*lam-2*x-target_x)%p==0
        assert (lam*(x-target_x)-y-target_y)%p==0
    assert all((3+s*9)%3==0 for s in (1,-1))
    assert (3-9*2)%5==0 and (3+9*2)%5!=0
    print('CM sign ambiguity at order 3, resolved at order 5 and by differential',flush=True)


def twist_checks():
    # The two toy field models are recreated with FLINT, which verifies irreducibility.
    # All |i|,|j| <= 3 net values come from the coordinate polar identity, not a determinant.
    for p, polynomial in [(2, [1,1,0,0,1,0,1,0,0,0,0,0,1]), (5, [2,0,1,0,1])]:
        mod = fmpz_mod_poly_ctx(p)(polynomial)
        assert mod.is_irreducible()
        field = fq_default_ctx(modulus=mod)
        T = field.gen()
        if p == 2:
            g = T**273
            assert g**15 == 1 and g**5 != 1 and g**3 != 1
            scalars = [field.zero()] + [g**i for i in range(15)]
            points = [(x,y) for x in scalars for y in scalars if y*y+g*y==x**3]
            u, A, B, f = T**91, 0, 0, 1
            assert u**3 == g
            q,r,e = 16,4,3
        else:
            alpha = T*T
            assert alpha**25==alpha and T**25==-T
            scalars = [field(i)+j*alpha for i in range(5) for j in range(5)]
            points = [(x,y) for x in scalars for y in scalars
                      if y*y==x**3+alpha**2*x+alpha**3 and y!=0]
            u, A, B, f = T, 1, 1, 0
            q,r,e = 25,5,2
        assert len(set(map(str,scalars)))==q
        scale = u**(q-1)
        assert scale!=1 and scale**e==1
        second = next(pt for pt in points if pt[0]!=points[0][0])
        P,Q = [(x/(u*u),y/u**3) for x,y in [points[0],second]]
        for x,y in (P,Q):
            assert y*y+f*y==x**3+A*x+B and 2*y+f!=0
            assert x**q==x/scale**2 and y**q==y/scale**3
        def plus(U,V):
            if U is None or V is None:
                return U if V is None else V
            x,y = U
            x1,y1 = V
            if x==x1 and y+y1+f==0:
                return None
            slope = (3*x*x+A)/(2*y+f) if x==x1 else (y-y1)/(x-x1)
            abscissa = slope*slope-x-x1
            return abscissa,slope*(x-abscissa)-y-f
        def three(U):
            table = [None,U]
            for _ in range(2):
                table.append(plus(table[-1],U))
            return {**dict(enumerate(table)),**{-j:(Z[0],-Z[1]-f) if Z else None
                                                  for j,Z in enumerate(table)}}
        def polar_grid(P,Q):
            pu,qu=three(P),three(Q)
            points = {(i,j):plus(pu[i],qu[j]) for i in pu for j in qu}
            w={(0,0):field.zero(), (1,0):field.one(), (0,1):field.one(), (1,1):field.one()}
            for _ in range(7):
                for (i,j),v in list(w.items()):
                    w[-i,-j]=-v
                    if (2*i,2*j) in points and v!=0 and points[i,j] is not None:
                        w[2*i,2*j]=(2*points[i,j][1]+f)*v**4
                for (i,j),(k,l) in product(list(w),repeat=2):
                    if (i+k,j+l) not in points or (i+k,j+l) in w:
                        continue
                    if (i-k,j-l) not in w or w[i-k,j-l]==0 or not points[i,j] or not points[k,l]:
                        continue
                    w[i+k,j+l]=(points[k,l][0]-points[i,j][0])*w[i,j]**2*w[k,l]**2/w[i-k,j-l]
            assert len(w)==49, sorted(set(points)-set(w))
            return w,points
        ws,table=polar_grid(P,Q)
        wr,_=polar_grid(tuple(x**r for x in P),tuple(x**r for x in Q))
        hits=[]
        for (i,j),W in sorted(ws.items()):
            if (i,j)==(0,0):
                continue
            D=i*i-i*j+j*j
            assert wr[i,j]==W**r
            assert W**q==scale**(1-D)*W
            result=1-scale**(D-1)*(W*wr[i,j])**(r-1)
            assert result==(1 if table[i,j] is None else 0)
            if result==1:
                hits.append((i,j))
        print('twist',p,'48 checks, support',hits,flush=True)


def verify_split():
    # Formal derivative with respect to the argument, independently of its t-dependence.
    # Use a second-order dual-number algebra for the direct finite divisor sum.
    ran=0
    for p in (2,3,5,7):
        R=fmpz_mod_poly_ctx(p**2)
        x=R([0,1])
        for n0 in (7,13,18,28,36,38):
            L=isqrt(n0-1)+1
            H=(n0+L-1)//L
            count=n0+L
            U=R([1 if p==2 else 2, 2, 1, 0, 3, 1, 4, 0, 1][:2*L+1])
            def mul(F,G):
                return F.mul_low(G,count)
            def reciprocal(F):
                return F.inverse_series_trunc(count)
            V=reciprocal(U)
            def multiply_dual(a,b):
                return mul(a[0],b[0]),mul(a[1],b[0])+mul(a[0],b[1])
            direct,deriv=R([]),R([])
            uk=vk=(R([1]),R([]))
            for k in range(1,count):
                uk=multiply_dual(uk,(U,R([1])))
                vk=multiply_dual(vk,(V,-mul(V,V)))
                for j in range(k,count,k):
                    direct+=k*mul(x**j,uk[0]+vk[0])
                    deriv+=k*mul(x**j,uk[1]+vk[1])
            split,dsplit=R([]),R([])
            for a in range(1,H+1):
                xa=x**a
                prod=mul(xa,U)
                den1=reciprocal(1-prod)
                den2=reciprocal(U-xa)
                split+=mul(prod,mul(den1,den1)+mul(den2,den2))
                dsplit+=mul(xa,mul(1+prod,mul(den1,mul(den1,den1)))-
                            mul(U+xa,mul(den2,mul(den2,den2))))
            for k in range(1,L+1):
                pref=mul(x**((H+1)*k),reciprocal(1-x**k))
                split+=k*mul(pref,U.pow_trunc(k,count)+V.pow_trunc(k,count))
                dsplit+=k*k*mul(pref,U.pow_trunc(k-1,count)-V.pow_trunc(k+1,count))
            assert split==direct and dsplit==deriv
            ran+=1
    print('split and partial derivative over nonfields',ran,'cases',flush=True)


def check_lagrange():
    # Verify interpolation on a basis, including partial blocks and S' weights.
    p,c,M,L=31,3,8,4
    modulus=p**2
    nodes=[pow(c,r,modulus) for r in range(M)]
    assert len({t%p for t in nodes})==M
    R=fmpz_mod_poly_ctx(modulus)
    x=R([0,1])
    poly=R([1])
    for t in nodes:
        poly*=x-t
    for j in range(1,M+1):
        assert (c**(M-1)*(1-c**j)*int(poly[j])-(c**M-c**(j-1))*int(poly[j-1]))%modulus==0
    cardinals=[]
    for r,t in enumerate(nodes):
        denom=int(poly.derivative()(t))
        if r:
            old=nodes[r-1]
            assert (denom*(old-nodes[-1])-c**(M-2)*(t-1)*int(poly.derivative()(old)))%modulus==0
        q,remainder=divmod(poly,x-t)
        assert remainder.is_zero()
        for j in range(M):
            assert (int(poly[j])+t*int(q[j])-(int(q[j-1]) if j>0 else 0))%modulus==0
        cardinals.append(q*pow(denom,-1,modulus))
    n=0
    for K in (0,2,3,7,8,9,10,11,13,19):
        for lam in (1,2,7,15):
            for h in range(M*L):
                col=h%L
                for derivative in (False,True):
                    def evaluation(n):
                        return ((n*lam**(n-1) if n else 0) if derivative else lam**n)
                    through=K+derivative
                    actual=sum(t**(h//L)*sum(int(card[j])*evaluation(col+L*j)
                               for j in range((through-col)//L+1))
                               for t,card in zip(nodes,cardinals))
                    expected=evaluation(h) if h<=through else 0
                    assert (actual-expected)%modulus==0
                    n+=1
    print('basis checks, partial blocks and derivative',n,flush=True)



def twist_degree():
    # Supersingular j=0 models over F_2 with minimum isomorphism field F_256.
    def traces(a):
        card=1+sum((y*y+y-x**3-a*x)%2==0 for x,y in product(range(2),repeat=2))
        ta=3-card
        ans=[2,ta]
        for _ in range(7):
            ans.append(ta*ans[-1]-2*ans[-2])
        return ans
    t0=traces(0)
    t1=traces(1)
    assert [j for j in range(1,9) if t0[j]==t1[j]]==[8]
    k=fq_default_ctx(2,8)
    a=k.gen()
    elements=[sum((a**j for j in range(8) if i & (1<<j)),k.zero()) for i in range(256)]
    s=next(s for s in elements if s**4+s+1==0)
    t=next(t for t in elements if t*t+t==s**6)
    assert t**16!=t
    for x in elements:
        assert x**3+x+(s*x+t)**2+s*x+t==(x+s**2)**3
    print('j=0 first possible isomorphism degree',8, 'traces', t0[1:], t1[1:],flush=True)


def count_small_models():
    for p, a, b, card in [(67,0,7,79),(73,1,0,80)]:
        assert card == 1+sum(1 for x in range(p) for y in range(p)
                            if (y*y-x**3-a*x-b)%p==0)
    print('prime model point counts 79,80',flush=True)



def doubling_check():
    # Hasse-jet determinant from the binomial expansion of the square root.
    # Restrict to the single smooth model y^2=x^3+x+1 over F_17.
    p=17
    R=fmpz_mod_poly_ctx(p)
    T=R([0,1])
    pts=[(0,1),(6,6)]
    def D(v):
        n=sum(v)
        if n==0:
            return 0
        rows=[]
        scale=pow(pts[1][0]-pts[0][0],-v[0]*v[1],p)
        for m,(x,y) in zip(v,pts):
            if not m:
                continue
            assert 0<m<p and (y*y-x**3-x-1)%p==0
            scale=scale*pow(2*y,m*(m-1)//2,p)%p
            X=T+x
            u=(X**3+X+1-y*y)*pow(y*y,-1,p)
            Y=R([y])
            term=R([y])
            for j in range(1,m):
                term=term.mul_low(u,m)*(3-2*j)*pow(2*j,-1,p)
                Y+=term
            assert (Y**2-X**3-X-1).truncate(m).is_zero()
            funcs=[R([1])]+[X**(l//2) if l%2==0 else Y*X**((l-3)//2) for l in range(2,n+1)]
            rows.extend([[int(f[j]) for f in funcs] for j in range(m)])
        return int(nmod_mat(rows,p).det())*scale%p
    nonzero=zero=0
    for a,c in product(range(5,10),range(0,7)):
        b=(a%2,c%2) if (a%2 or c%2) else (2,0)
        i,j=(a+b[0])//2,(c+b[1])//2
        k,l=(a-b[0])//2,(c-b[1])//2
        lhs=D((a,c))*D(b)%p
        rhs=(D((i+1,j))*D((i-1,j))*D((k,l))**2-D((k+1,l))*D((k-1,l))*D((i,j))**2)%p
        assert lhs==rhs
        nonzero+=bool(lhs)
        zero+=not lhs
    print('independent doubling identities outside the base case',nonzero,'nonzero,',zero,'zero',flush=True)


if __name__ == '__main__':
    scalar_isometry()
    cm_sign()
    count_small_models()
    doubling_check()
    shell_cases()
    twist_checks()
    twist_degree()
    verify_split()
    check_lagrange()
