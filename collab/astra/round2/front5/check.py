"""Finite algebra checks for Front 5. All models are toy examples, not an ECDLP solver."""
from math import factorial, gcd, isqrt
from itertools import product
from functools import lru_cache

def points(p, A, B):
    return [(x,y) for x in range(p) for y in range(p) if (y*y - x**3 - A*x - B) % p == 0]

def solve_or_rank(matrix,p,dim):
    a=[row[:] for row in matrix]
    r=0
    for j in range(dim):
        i=next((i for i in range(r,len(a)) if a[i][j] % p),None)
        if i is None:
            continue
        a[r],a[i]=a[i],a[r]
        a[r]=[x*pow(a[r][j],-1,p)%p for x in a[r]]
        for i in range(len(a)):
            if i!=r:
                a[i]=[(x-a[i][j]*y)%p for x,y in zip(a[i],a[r])]
        r+=1
    return r, [row[-1] for row in a]

def abp():
    p=19
    P=points(p,0,2)
    assert len(P)==12
    # Six positive multiples with P=(first finite point) as generator.
    def add(R,Q):
        x,y=R
        u,v=Q
        a=((v-y)*pow(u-x,-1,p) if x!=u else 3*x*x*pow(2*y,-1,p))%p
        b=(a*a-u-x)%p
        return b,(a*(x-b)-y)%p
    H=[P[0]]
    for i in range(5):
        H.append(add(P[0],H[-1]))
    assert len({x for x,y in H})==6
    poles=[a for a in range(p) if all(a!=x for x,y in P)][:7]
    def row(Q):
        if Q is None:
            return [1]+[0]*12
        x,y=Q
        b=[pow(x-a,-1,p) for a in poles]
        return [1]+b[1:]+[y*b[0]*b[i]%p for i in range(1,7)]
    group=[None]+P
    mat=[row(Q)+[int(Q is None or Q in H)] for Q in group]
    rank,sol=solve_or_rank(mat,p,13)
    assert rank==13 and all(sum(x*y for x,y in zip(R,sol))%p==R[-1] for R in mat)
    width=4
    assert width**2 >= sum(bool(v) for v in sol)
    assert 4*2<13
    print("affine ABP",H,"external poles",poles,"coefficients",sol)
    # Trace width = ceil(sqrt M) for k=2 over a full-rank field.
    for m in (5,7,11,13,17,43):
        size=isqrt(m-1)+1
        for a,b in product(range(m),repeat=2):
            X=[[int(i*size+j==a) for j in range(size)] for i in range(size)]
            Y=[[int(j*size+i<m and ((j*size+i+b)%m)<=m//2) for j in range(size)] for i in range(size)]
            assert sum(X[i][j]*Y[j][i] for i in range(size) for j in range(size))==int((a+b)%m<=m//2)
    print("closed trace widths", [isqrt(m-1)+1 for m in (5,7,11,13,17,43)])

def dyadic():
    # E:y^2=x^3-x over split toy fields. Group finite fibers by multiplication by 2^s.
    totals={}
    for p in (97,193,257):
        P=points(p,-1,0)
        def dbl(Q):
            if not Q or Q[1]==0:
                return None
            x,y=Q
            a=(3*x*x-1)*pow(2*y,-1,p)%p
            z=(a*a-2*x)%p
            return z,(a*(x-z)-y)%p
        for s in (1,2,3):
            groups={}
            for Q in P:
                t=Q
                v=[]
                for _ in range(s):
                    if not t:
                        break
                    x,y=t
                    v.append([1,x,y,x*x%p])
                    t=dbl(t)
                if t and dbl(t) and dbl(t)[0]!=t[0]:
                    groups.setdefault(t,[]).append(v)
            for t,block in groups.items():
                if len(block)!=4**s:
                    continue
                for k in (1,2,3,4):
                    M=[]
                    for v in block:
                        row=[1]
                        for w in v:
                            row=[a*b%p for a in row for b in w[:k]]
                        M.append(row)
                    assert solve_or_rank(M,p,k**s)[0]==k**s
                totals[p,s]=totals.get((p,s),0)+1
    assert any(s>=2 for (p,s) in totals)
    print("full dyadic fibers, rank k^s for k=1..4", totals)

def gluings():
    p=101
    def roots(a):return [x for x in range(p) if (x*x-a)%p==0]
    squares=[len(roots(a)) for a in range(p)]
    for c1,c0 in product(range(1,30),repeat=2):
        if (1+c1+c0)*(c1*c1-4*c0)%p==0:
            continue
        a,b,c,d=1,c1-1,c0-c1,-c0
        f=lambda x:(a*x**3+b*x*x+c*x+d)%p
        g=lambda x:(d*x**3+c*x*x+b*x+a)%p
        n1=1+sum(squares[f(x)] for x in range(p))
        n2=1+sum(squares[g(x)] for x in range(p))
        if n1%2 or n1==n2 or 102 in (n1,n2):
            continue
        m=n1
        while m%2==0:
            m//=2
        if m>45 and all(m%k for k in range(2,isqrt(m)+1)):
            break
    def j(a,b,c,d):
        r=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
        return 256*pow(b*b-3*a*c,3,p)*pow(a*a*r,-1,p)%p
    j2=j(d,c,b,a)
    assert (n1,n2)==(94,104)
    C=[(x,y) for x in range(p) for y in roots(f(x*x))]
    assert len(C)==94
    car=[Q for Q in C if Q[0]!=1]
    assert len(car)==93
    pairs=[]
    for i,(x,y) in enumerate(car):
        for u,v in car[i+1:]:
            if (x+u)%p==0 and y==v and y!=0:
                pairs.append(((x,y),(u,v)))
    assert len(pairs)>24
    print("gluing",c1,c0,"E2 j",j2,"1728 mod p",1728%p,"actual pairs",len(car)*(len(car)-1)//2,"nonzero full kernel pairs",len(pairs))

def semaev():
    total=0
    counter=None
    for p,A,B in [(7,2,1),(13,2,0),(19,0,2),(37,5,0)]:
        for x,y in points(p,A,B):
            if y==0:continue
            for s,t in product(range(p),repeat=2):
                lhs=(s*s-4*t)*x*x-2*(s*t+A*s+2*B)*x+(t-A)**2-4*B*s
                rhs=(t-x*s-A-2*x*x)**2-4*y*y*(s+x)
                assert (lhs-rhs)%p==0
                total+=1
            for width in range(2,(p-1)//2):
                for a,b in product(range(width+1,2*width+1),range(1,width+1)):
                    if a+b>2*width or a-b>width or a*b>width*width:continue
                    s,t=a+b,a*b
                    if (s*s-4*t)*x*x%p==(2*(s*t+A*s+2*B)*x-(t-A)**2+4*B*s)%p and not counter:
                        counter=(p,A,B,x,y,width,a,b)
    assert counter
    print("semaev",total,"box counterexample",counter)

def crt_models():
    count=0
    for p in [7,11,13,17,19,23,29,31,37,41]:
        smooth=set()
        for x in range(p):
            # t mod p is a root of the reduced cubic. t mod 5=2 gives split tangents.
            t=next(xx for xx in range(x,5*p,p) if xx%5==2)
            for a in range(p):
                b=(-x**3-a*x)%p
                if (4*a**3+27*b*b)%p==0:continue
                smooth.add((a,b))
                for h in (1,3,7,20):
                    v=(a+3*t*t)*pow(5**h,-1,p)%p
                    if v%5==0:v+=p
                    U=v*5**h
                    A=-3*t*t+U
                    B=2*t**3-t*U
                    assert A%p==a and B%p==b
                    disc=4*A**3+27*B*B
                    assert disc==U**2*(4*U-9*t*t)
                    assert disc%5**(2*h)==0 and disc%5**(2*h+1)!=0 and A%5
                    if h==20:assert max(abs(A),abs(B))<p*5**(2*h)
                    count+=1
        assert len(smooth)*3>=p*(p-2)
    print("split lifts",count)

def conductor():
    # x=-10u+3, y=10w, and the twist by d=2.
    p=101
    assert pow(2,(p-1)//2,p)==p-1
    for d,expected in [(1,(104,2,1)),(2,(100,2,5))]:
        A,B=-27*d**2%p,154*d**3%p
        def add(R,Q):
            if R is None: return Q
            if Q is None: return R
            x,y=R
            u,v=Q
            if x==u and (y+v)%p==0: return None
            a=((v-y)*pow(u-x,-1,p) if x!=u else (3*x*x+A)*pow(2*y,-1,p))%p
            b=(a*a-u-x)%p
            return b,(a*(x-b)-y)%p
        E=[None]+points(p,A,B)
        stats=(len(E),sum(add(P,P) is None for P in E),
               sum(add(add(add(P,P),add(P,P)),P) is None for P in E))
        assert stats==expected
        print("E2 twist",d,"order, 2- and 5-torsion",stats)

if __name__=="__main__":
    assert __debug__
    conductor()
    abp()
    dyadic()
    gluings()
    semaev()
    crt_models()
    print("PASS")
