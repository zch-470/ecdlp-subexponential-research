"""Exact toy checks of the low-rank coherent-sample compiler.
Run python -E -B astra/round2/transfer/check_compiler.py. Standard library only.
"""
from itertools import product
from functools import lru_cache
from math import gcd, prod
from collections import Counter


def division(coeff, x, y, m):
    # Integral division polynomials on a long model, with unit psi_2.
    a1,a2,a3,a4,a6=coeff
    b2,b4,b6=a1*a1+4*a2, 2*a4+a1*a3, a3*a3+4*a6
    b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    w2=2*y+a1*x+a3
    w3=3*x**4+b2*x**3+3*b4*x*x+3*b6*x+b8
    w4=w2*(2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x+
           (b2*b8-b4*b6)*x+b4*b8-b6**2)
    seed=[0,1,w2%m,w3%m,w4%m]
    inv=pow(w2,-1,m)
    @lru_cache(maxsize=None)
    def w(j):
        if j<0:
            return -w(-j)%m
        if j<5:
            return seed[j]
        i=j//2
        if j%2:
            return (w(i+2)*w(i)**3-w(i-1)*w(i+1)**3)%m
        return (w(i)*inv*(w(i+2)*w(i-1)**2-w(i-2)*w(i+1)**2))%m
    return w


def lifted(p,prec,c,P,order):
    a1,a2,a3,a4,a6=c
    b2,b4,b6=a1*a1+4*a2, 2*a4+a1*a3, a3*a3+4*a6
    b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    assert (-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6)%p
    def eq(x,y):
        return y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6
    x,y=P
    assert not eq(x,y)%p
    assert [i for i in range(1,order+1) if not division(c,x,y,p)(i)] == [order]
    m=p
    for _ in range(prec-1):
        candidates=[]
        for i,j in product(range(p),repeat=2):
            u,v=x+m*i,y+m*j
            if eq(u,v)%(p*m)==0 and division(c,u,v,p*m)(order)==0:
                candidates.append((u,v))
        (x,y),=candidates
        m*=p
    return division(c,x,y,m)


def add(a,b,f=1):
    return tuple(x+f*y for x,y in zip(a,b))


def basis(matrix,d,p):
    # Pick an invertible minor over the residue field.
    rows={}
    positions=[]
    for i,row in enumerate(matrix):
        r=list(row)
        for j,v in rows.items():
            r=[(x-r[j]*y)%p for x,y in zip(r,v)]
        j=next((j for j,x in enumerate(r) if x%p),None)
        if j is None:
            continue
        assert len(rows)<d
        positions.append(i)
        rows[j]=[x*pow(r[j],-1,p)%p for x in r]
    assert len(rows)==d
    return positions,list(rows)


def inverse(a,p,m):
    d=len(a)
    mat=[row+[int(i==j) for j in range(d)] for i,row in enumerate(a)]
    for i in range(d):
        k=next(k for k in range(i,d) if mat[k][i]%p)
        mat[i],mat[k]=mat[k],mat[i]
        u=pow(mat[i][i],-1,m)
        mat[i]=[x*u%m for x in mat[i]]
        for k in range(d):
            if k!=i:
                mat[k]=[(y-mat[k][i]*x)%m for x,y in zip(mat[i],mat[k])]
    assert all(row[:d]==[int(i==j) for j in range(d)] for i,row in enumerate(mat))
    return [row[d:] for row in mat]


class Kernel:
    """Field-independent recursion, reading only a finite bounded sample table.
    The lazy test oracle checks every short label requested by the recursion.
    Production can materialize the whole box or accepted grid probes in advance.
    """
    def __init__(self,p,prec,G,r,grid,theta):
        self.p,self.m=p,p**prec
        self.G,self.r=G,r
        self.stats=Counter()
        self.grid=grid
        self.limit=max(max(map(abs,t)) for t in grid)*4+4
        @lru_cache(maxsize=None)
        def short(v):
            assert len(v)==r and max(map(abs,v))<=self.limit
            self.stats["short"]+=1
            return theta(v)%self.m
        self.short=short
        K=[[short(add(a,b))*short(add(a,b,-1))%self.m for b in grid] for a in grid]
        rows,cols=basis(K,2**G,p)
        self.A=[grid[i] for i in rows]
        self.B=[grid[i] for i in cols]
        mat=[[K[i][j] for j in cols] for i in rows]
        self.inv=inverse(mat,p,self.m)
        self.pivots={}
        for e in product((0,1),repeat=r):
            if short(e)%p==0:
                self.stats["zero parity"]+=1
            T=next(t for t in grid if short(add(e,t,2))%p)
            self.pivots[e]=(T,pow(short(add(e,T,2)),-1,self.m))

    def children(self,v):
        z=tuple(x//2 for x in v)
        e=tuple(x%2 for x in v)
        T,unit=self.pivots[e]
        X,Y=add(add(z,e),T),add(z,T,-1)
        left=[(add(X,b),add(X,b,-1)) for b in self.B]
        right=[(add(a,Y),add(a,Y,-1)) for a in self.A]
        return left,right,unit

    def __call__(self,v):
        if max(map(abs,v))<=self.limit:
            return self.short(v)
        levels=[{v}]
        k=0
        # Toy checker stores all reachable frontiers for the exact comparison.
        while any(max(map(abs,w))>self.limit for w in levels[-1]):
            nxt=set()
            for w in levels[-1]:
                for group in self.children(w)[:2]:
                    for a,b in group:
                        nxt.update((a,b))
            k+=1
            D=1<<k
            for w in nxt:
                assert any(max(abs(x*D-sgn*y) for x,y in zip(w,v))<=self.limit*D
                           for sgn in (1,-1))
            self.stats["max frontier"]=max(self.stats["max frontier"],len(nxt))
            levels.append(nxt)
        table={w:self.short(w) for w in levels.pop()}
        while levels:
            out={}
            for w in levels.pop():
                left,right,unit=self.children(w)
                L=[table[a]*table[b]%self.m for a,b in left]
                R=[table[a]*table[b]%self.m for a,b in right]
                val=sum(L[i]*sum(c*r for c,r in zip(row,R))
                        for i,row in enumerate(self.inv))
                out[w]=val*unit%self.m
                self.stats["reconstructed"]+=1
            table=out
        return table[v]


def products():
    tests=[
        (2,5,(0,0,1,1,0),(0,0),5),
        (3,4,(0,0,0,2,1),(0,1),7),
        (5,3,(0,0,0,2,1),(0,1),7),
        (7,3,(0,0,0,0,3),(1,2),13),
    ]
    for p,prec,c,P,o in tests:
        m=p**prec
        W=lifted(p,prec,c,P,o)
        # Two elliptic factors and an arbitrary quadratic change of frame.
        @lru_cache(maxsize=None)
        def theta(v):
            a,b,i,j=v
            val=W(a+2*i-j)*W(b+i+3*j)
            frame=a*a-5*a*j+i*b+3*j*j-2*i*i
            return (1+p)*pow(1+2*p,frame,m)*val%m
        grid=[(a,b,0,0) for a,b in product((0,1),repeat=2)]
        engine=Kernel(p,prec,2,4,grid,theta)
        cases=[(0,0,0,0),(1,-2,3,-4),(o*131,-o*27,0,0),
               (31,-2,61,-73),(-1003,2049,-45,26),
               (2**37+13, -(2**49)+1,-161,6*o+1)]
        for v in cases:
            assert engine(v)==theta(v)
        assert engine.stats["zero parity"] and engine.stats["reconstructed"]
        print("product",p,prec,dict(engine.stats))


def descent():
    p,prec=17,2
    m=p**prec
    W=lifted(p,prec,(0,0,0,1,5),(2,7),15)
    rho=W(16)**2*W(2)*pow(W(17),-1,m)%m
    chi=W(16)*pow(rho,-1,m)%m
    nu=rho*pow(chi,-7,m)%m
    assert pow(nu,2,m)==chi and pow(nu,15,m)==rho
    s=pow(nu,pow(15,-1,p*(p-1)),m)
    def f(a):
        return W(a)*pow(s,-a*a,m)%m
    assert all(f(a+15)==f(a) for a in range(-75,76))
    h=[f(a) for a in range(15)]
    # Real order 5 and overlapping annihilator 25. The two directions are
    # isotropic modulo 25. A one-dimensional projection does not factor here.
    U,V=(1,1,7,7),(1,-1,7,-7)
    assert all(sum(x*y for x,y in zip(A,B))%25==0 for A,B in product((U,V),repeat=2))
    def joint(z,j,k):
        return prod(h[(5*a+3*(j*b+k*c))%15] for a,b,c in zip(z,U,V))%m
    @lru_cache(maxsize=None)
    def val1(z,k):
        return sum(joint(tuple(2*a for a in z),2*j,2*k) for j in range(25))%m
    def T1(v):
        return val1(tuple(a%3 for a in v[:4]),v[4]%5)
    @lru_cache(maxsize=None)
    def val2(z):
        return sum(joint(tuple(4*a for a in z),2*j,4*k)
                   for j,k in product(range(25),repeat=2))%m
    def T2(v):
        return val2(tuple(a%3 for a in v))
    grid=list(product(range(3),repeat=4))
    layer1=Kernel(p,prec,4,5,[(*g,0) for g in grid],T1)
    layer2=Kernel(p,prec,4,4,grid,T2)
    for z in ((0,0,0,0),(1,2,1,0),(1,0,2,2)):
        ans=sum(layer1((*[2*x for x in z],2*k)) for k in range(25))%m
        assert ans==T2(z)
    for z in ((14,-13,16,15),(-22,37,17,16),(20,1,-4,10)):
        assert layer2(z)==T2(z)
        assert layer1((*z,-21))==T1((*z,-21))
    assert any(T2(z)%p for z in grid) and any(T2(z)==0 for z in grid)
    print("G=4 partial and full descent",dict(layer1.stats),dict(layer2.stats))


if __name__=="__main__":
    products()
    descent()

