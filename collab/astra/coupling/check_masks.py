"""Finite mathematical tests for the universal coefficient theorem. Python 3.10+, no packages."""
from collections import Counter
from itertools import product
from math import gcd
from random import Random


class Field:
    """Integer labels for polynomial-basis elements; precompute operations for tiny fields."""
    def __init__(self, p, poly):
        e = len(poly)
        q = self.q = p**e
        self.p = p
        self.E = range(q)
        digits = [[(i//p**j) % p for j in range(e)] for i in self.E]
        def enc(a):
            return sum(u % p * p**j for j, u in enumerate(a))
        self.add = [[enc(x+y for x,y in zip(a,b)) for b in digits] for a in digits]
        self.neg = [enc(-x for x in a) for a in digits]
        def times(a,b):
            c = [0]*(2*e-1)
            for i,x in enumerate(a):
                for j,y in enumerate(b):
                    c[i+j] += x*y
            for k in range(2*e-2,e-1,-1):
                for j,u in enumerate(poly):
                    c[k-e+j] -= u*c[k]
            return enc(c[:e])
        self.mul = [[times(a,b) for b in digits] for a in digits]
        self.inv = [None]+[row.index(1) for row in self.mul[1:]]  # certifies field
    def pow(self, a, n):
        if a == 0:
            assert n > 0
            return 0
        n %= self.q-1
        u = 1
        while n:
            if n & 1:
                u = self.mul[u][a]
            a = self.mul[a][a]
            n >>= 1
        return u

class Curve:
    """y^2 + (c + h*x)*y = x^3 + a*x + b; h=1 for ordinary binary examples."""
    def __init__(self, F, a, b, h=0):
        self.F = F
        self.a,self.b,self.c,self.h = a,b,int(F.p==2 and not h),h
        A,T = F.add,F.mul
        if h:
            assert F.p==2 and a==0 and b!=0
            self.pts=[None]+[(x,y) for x,y in product(F.E,repeat=2)
                      if A[T[y][y]][T[x][y]]==A[T[T[x][x]][x]][b]]
            return
        if not self.c:
            assert A[T[4%F.p][F.pow(a,3)]][T[27%F.p][T[b][b]]] != 0
        roots = [[] for _ in F.E]
        for y in F.E:
            roots[A[T[y][y]][T[self.c][y]]].append(y)
        self.pts = [None]+[(x,y) for x in F.E
                           for y in roots[A[A[T[T[x][x]][x]][T[a][x]]][b]]]
    def plus(self,P,Q):
        if P is None: return Q
        if Q is None: return P
        F = self.F
        A,T,N = F.add,F.mul,F.neg
        x,y = P
        u,v = Q
        if x == u:
            den = self.vertical(P)
            if y != v or not den:
                return None
            slope = T[A[A[T[3%F.p][T[x][x]]][self.a]][N[T[self.h][y]]]][F.inv[den]]
        else:
            slope = T[A[v][N[y]]][F.inv[A[u][N[x]]]]
        s = A[T[slope][A[slope][self.h]]][N[A[x][u]]]
        return (s,N[A[A[T[slope][A[s][N[x]]]][y]][A[self.c][T[self.h][s]]]])
    def vertical(self,P):
        F=self.F
        x,y=P
        return F.add[F.add[y][y]][F.add[self.c][F.mul[self.h][x]]]
    def multiples(self,P):
        L = [None]
        Q = P
        while Q is not None:
            L.append(Q)
            assert len(L)<=len(self.pts)
            Q = self.plus(Q,P)
        return L

def echelon(F, rows, cols):
    """Normalized rows keyed by pivot."""
    A,T,N = F.add,F.mul,F.neg
    piv = {}
    for row in rows:
        v = list(row)
        assert len(v)==cols
        for j, x in enumerate(v):
            if not x: continue
            if j not in piv:
                piv[j] = [T[F.inv[x]][y] for y in v]
                break
            tx = T[N[x]]
            v[j:] = [A[y][tx[z]] for y,z in zip(v[j:],piv[j][j:])]
    return piv

def kernel_line(F,rows,d):
    piv = echelon(F,rows,d)
    assert len(piv)==d-1
    v = [int(i not in piv) for i in range(d)]
    for i in sorted(piv, reverse=True):
        for j in range(i+1,d):
            v[i] = F.add[v[i]][F.neg[F.mul[piv[i][j]][v[j]]]]
    return v

def normalized(C,L):
    F = C.F
    A,T,N = F.add,F.mul,F.neg
    r = len(L)
    x,y = L[1]
    W = [0,1,C.vertical(L[1])]
    for i in range(2,r):
        W.append(T[T[A[x][N[L[i][0]]]][T[W[i]][W[i]]]][F.inv[W[i-1]]])
    assert W[r]==0
    # Ward around (r+1)/2 and (r+1)/2+1, including the even index.
    for m in (r+1, r+2):
        if m==4:
            W.append(T[C.vertical(L[2])][F.pow(W[2],4)])
            continue
        u,v = (m+1)//2,(m-1)//2
        if m%2==0: u,v = m//2+1,m//2-1
        W.append(T[A[T[T[W[u+1]][W[u-1]]][T[W[v]][W[v]]]]
                    [N[T[T[W[v+1]][W[v-1]]][T[W[u]][W[u]]]]]][F.inv[W[u-v]]])
    rho = T[T[T[W[r+1]][W[r+1]]][W[2]]][F.inv[W[r+2]]]
    nu = T[rho][F.pow(T[W[r+1]][F.inv[rho]],-(r-1)//2)]
    for mu in range(1,F.q):
        if F.pow(mu,r) != nu: continue
        f = [T[w][F.pow(mu,-i*i)] for i,w in enumerate(W)]
        assert f[r:]==f[:3] and all(f[r-i]==N[f[i]] for i in range(r))
        yield [T[z][F.inv[f[1]]] for z in f[:r]]

def matrix_test(F,f):
    r = len(f)
    A,N = F.add,F.neg
    assert len(echelon(F,([f[(x+i)%r] for i in range(r)] for x in range(r)),r))==r-1
    # Sharp ordinary-anchor cover for each center. Work with integer lifts,
    # including the negative ordinary anchor -i, then reduce only array indices.
    by_cell=Counter()
    for t in range(r):
        pairs=[(0,1)]+[(i,-i) for i in range(1,(r+1)//2)]
        for i,l in pairs:
            j,k=t-i,t-l
            assert j+i==k+l==t and j%r!=k%r
            weight=F.inv[f[l]]
            for pos,value in [((j%r,i%r),f[l]),((k%r,l%r),N[f[i]])]:
                by_cell[pos]=A[by_cell[pos]][F.mul[weight][value]]
    assert len(by_cell)==r*r and set(by_cell.values())=={1}
    # Each pair column has one positive and one negative incidence for each x.
    def constraints():
        for x in range(1,r):
            for j in range(r):
                row = [0]*(r*r)
                for k in range(r):
                    row[j*r+k] = f[(k+1-j+x)%r]
                    row[k*r+j] = A[row[k*r+j]][N[F.mul[f[(j+1-k)%r]][f[(1+x)%r]]]]
                # f_1=1 for net normalization
                s=0
                for z in row: s=A[s][z]
                assert s==0 and all(row[k*r+k]==0 for k in range(r))
                yield row
    assert f[1]==1
    if r<=19:
        rank=len(echelon(F,constraints(),r*r))
        assert rank==r*r-r-1
    if r<=11:
        # Independently allow every ordinary anchor l, including zero:
        # at fixed t use all oriented edges up to sign. The image contains
        # the all-ones array, and the nonhit kernel in that image has rank 1.
        def edges():
            for t in range(r):
                for j in range(r):
                    for k in range(j+1,r):
                        i,l=(t-j)%r,(t-k)%r
                        row=[0]*(r*r)
                        row[j*r+i]=f[l]
                        row[k*r+l]=N[f[i]]
                        yield row
        image=echelon(F,edges(),r*r)
        assert len(image)==r*(r-1)
        assert len(echelon(F,[*image.values(),[1]*(r*r)],r*r))==len(image)
        def project():
            for v in image.values():
                w=[]
                for j in range(r):
                    for x in range(1,r):
                        s=0
                        for i in range(r):
                            s=A[s][F.mul[v[j*r+i]][f[(i+x)%r]]]
                        w.append(s)
                yield w
        assert len(echelon(F,project(),r*(r-1)))==len(image)-1
    # Coupled residue windows, band masks, and a star must fail.
    masks = [lambda j,k:j//2==k//2, lambda j,k:(k-j)%r<=1, lambda j,k:j==0]
    for mask in masks:
        for row in constraints():
            s=0
            for pos,v in enumerate(row):
                if v and mask(*divmod(pos,r)): s=A[s][v]
            if s: break
        else: raise AssertionError("sparse mask passed")
    # Independent perturbations for a single fixed family have at most r-1 rows.
    rng = Random(r)
    samples=[]
    for x in range(1,r):
        n = [rng.randrange(F.q) for _ in range(r)]
        n[-x]=1
        samples.append([A[F.mul[n[j]][f[(k+1-j+x)%r]]]
            [N[F.mul[n[k]][F.mul[f[(1+x)%r]][f[(k+1-j)%r]]]]]
            for j,k in product(range(r),repeat=2)])
    assert len(echelon(F,samples,r*r))<=r-1

def span_test(C,M,ones=False):
    """Check the product-section span by independent interpolation in H^0((M^2+1)[O])."""
    F = C.F
    d = M*M+1
    pts = C.pts
    mult = {P:C.multiples(P) for P in pts}
    def scale(m,P): return mult[P][m%len(mult[P])]
    fibers = {}
    for P in pts: fibers.setdefault(scale(M,P),[]).append(P)
    assert len(fibers[None])==M*M
    def row(P):
        if P is None: return [0]*(d-1)+[1]
        x,y=P
        return [1]+[F.mul[1 if j%2==0 else y][1 if j in (0,3) else F.pow(x,(j-3*(j%2))//2)]
                    for j in range(2,d+1)]
    rows={P:row(P) for P in pts}
    rng=Random(241)
    coeffs=[]
    if ones:
        # delta=(1,...,1), choose d-1 distinct zeros and force their last companion.
        for _ in range(4*d):
            zeros=rng.sample(pts[1:],d-1)
            S=None
            for P in zeros: S=C.plus(S,P)
            if S is None: continue
            coeffs.append(kernel_line(F,[rows[P] for P in zeros],d))
    else:
        # delta=(1,M). For T=(MZ,-Z), the zeros are [M]^{-1} Z and -MZ.
        for Z,fib in fibers.items():
            if scale(M,Z) is None: continue
            coeffs.append(kernel_line(F,[rows[P] for P in fib],d))
    assert len(echelon(F,coeffs,d))==d
    V=next((Z for Z in fibers if Z and scale(M,Z) is None),next(Z for Z in fibers if Z))
    evals=[]
    for co in coeffs:
        out=[]
        for Y in fibers[V]:
            z=0
            for a,b in zip(co,rows[Y]): z=F.add[z][F.mul[a][b]]
            out.append(z)
        evals.append(out)
    assert len(echelon(F,evals,M*M))==M*M
    print(f"F{F.q}, M={M}, delta={'ones' if ones else '(1,M)'}, samples={len(coeffs)}, global rank={d}, fiber rank={M*M}, M*V_is_zero={scale(M,V) is None}")

def main():
    tests = [(2,[1,0,1,0,0],0,0,[11]),(3,[1,-1,0],2,0,[7]),
             (17,[0],0,1,[9]),(19,[0],1,1,[7]),(29,[0],0,1,[15]),
             (31,[0],2,6,[9]),(41,[0],3,4,[5]),(37,[0],1,2,[5]),(101,[0],0,1,[17]),(113,[0],0,1,[19])]
    for p,poly,a,b,orders in tests:
        F=Field(p,poly)
        C=Curve(F,a,b)
        Ls=[C.multiples(P) for P in C.pts]
        for r in orders:
            assert gcd(p,r)==1
            cases=[L for L in Ls if len(L)==r]
            assert cases,(F.q,r,sorted(set(map(len,Ls))))
            fs=list(normalized(C,cases[0]))
            assert fs,(F.q,r)
            for f in fs: matrix_test(F,f)
            print(f"F{F.q}, #E={len(Ls)}, exponent={max(map(len,Ls))}, r={r}, roots={len(fs)}, rank={r*r-r-1}, coupled masks rejected")
    K=Field(2,[1,1,0,0,0,0])
    span_test(Curve(K,0,0),3,True)
    for b in range(1,K.q):
        C=Curve(K,0,b,h=1)
        cases=[L for P in C.pts if len(L:=C.multiples(P))==3 and list(normalized(C,L))]
        if cases:
            fs=list(normalized(C,cases[0]))
            for f in fs: matrix_test(K,f)
            print(f"F64 ordinary, a6={b}, #E={len(C.pts)}, r=3, roots={len(fs)}, rank=5")
            break
    else: raise AssertionError("no ordinary example")
    span_test(Curve(Field(17,[3,0]),0,1),3)
    span_test(Curve(Field(29,[2,0]),0,1),5)
    span_test(Curve(Field(3,[2,1,0,0,0,0]),2,0),7,True)
    print("PASS")

if __name__=="__main__": main()



