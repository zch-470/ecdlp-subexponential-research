"""Small exact lattice checks and shared-radix identities for localize.md."""
from itertools import combinations, product
from collections import Counter
from math import gcd


def bezout(a,b):
    r,s,x,y=1,0,0,1
    while b:
        q=a//b
        a,b=b,a-q*b
        r,s,x,y=x,y,r-q*x,s-q*y
    return (a,r,s) if a>=0 else (-a,-r,-s)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mul(c,rows):
    return [dot(c,t) for t in zip(*rows)]


def add(x,y,c=1):
    return [u+c*v for u,v in zip(x,y)]


def det(A):
    if not A:
        return 1
    if len(A)==1:
        return A[0][0]
    return sum((-1)**i*c*det([row[:i]+row[i+1:] for row in A[1:]])
               for i,c in enumerate(A[0]) if c)


def adj(A):
    n=len(A)
    return [[(-1)**(i+j)*det([row[:i]+row[i+1:] for row in A[:j]+A[j+1:]])
             for j in range(n)] for i in range(n)]


def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def gram(A):
    return [[dot(x,y) for y in A] for x in A]


def kernel(B,forms,m):
    # Row basis of lattice of integral c with c B forms^t = 0 (mod m).
    rows=identity(len(B))
    for f in forms:
        v=mul(f,list(zip(*B)))
        for i in range(1,len(rows)):
            a,b=dot(rows[0],v),dot(rows[i],v)
            d,x,y=bezout(a,b)
            if d:
                rows[0],rows[i]=(mul([x,y],[rows[0],rows[i]]),
                                  mul([-b//d,a//d],[rows[0],rows[i]]))
        rows[0]=[a*(m//gcd(dot(rows[0],v),m)) for a in rows[0]]
    assert all(dot(mul(r,B),f)%m==0 for r in rows for f in forms)
    return rows


def matrix_test(m,u,w,B,hit,stats):
    # m odd. W=<u>, W'=<u,w>, u_0=1.
    t=len(B)
    eqs=[add(identity(4)[i],identity(4)[0],-u[i]) for i in (1,2,3)]
    L=kernel(B,[u],m)
    K=kernel(B,eqs,m)
    S=kernel(B,[u,w],m)
    dL,dK,dS=map(lambda A:abs(det(A)),(L,K,S))
    assert dK%dS==dS%dL==0
    gL=det(gram([mul(x,B) for x in L]))
    chi,rem=divmod(gL*(dK//dL),m**t)
    assert not rem and chi>0
    stats["checked"]+=1
    if not hit:return
    stats["contains"]+=1
    if gcd(chi,m)>1:
        stats["nonunit"]+=1
        if t==1:
            assert chi%m==0
            stats["elliptic"]+=1
        return
    assert t>=2 and dK==m*m*dL and dS==m*dL
    P=gram([mul(x,B) for x in S])
    assert all(x%m==0 for row in P for x in row)
    P=[[x//m for x in row] for row in P]
    assert det(P)==chi
    # Find v in L with v.w=1 mod m, hence of order m in L/S.
    v=[0]*t
    d=0
    for row in L:
        d,x,y=bezout(d,dot(mul(row,B),w))
        v=mul([x,y],[v,row])
    z=[x*pow(d,-1,m) for x in v]
    assert dot(mul(z,B),w)%m==1
    a=mul([m*x for x in z],adj(S))
    assert all(x%dS==0 for x in a)
    a=[x//det(S) for x in a]
    assert mul(a,S)==[m*x for x in z] and gcd(m,*a)==1
    assert dot(mul(a,P),a)==m*dot(mul(z,B),mul(z,B))
    stats["rank"+str(t)]+=1


def lattices():
    stats=Counter()
    for m in (3,5,7,9,11,13,15,17,25,35,49,65):
        a,b=next((a,b) for a,b in product(range(m),repeat=2)
                 if (a*a+b*b+1)%m==0)
        u=[1,0,a,b]
        w=[0,1,-b,a]
        frames=[(identity(4),identity(4))]
        for i,j in product(range(4),repeat=2):
            if i==j:continue
            for k in (-2,-1,1,2):
                F,I=identity(4),identity(4)
                F[i][j],I[i][j]=k,-k
                frames.append((F,I))
        # Include a primitive direction containing w, for the rank-one obstruction.
        F,I=identity(4),identity(4)
        F[1][2],F[1][3],I[1][2],I[1][3]=-b,a,b,-a
        frames.append((F,I))
        for F,I in frames:
            for t in range(1,5):
                for J in combinations(range(4),t):
                    hit=False
                    for s in range(m):
                        z=mul(add(w,u,s),I)
                        if all(z[i]%m==0 for i in range(4) if i not in J):
                            hit=True
                            break
                    matrix_test(m,u,w,[F[i] for i in J],hit,stats)
    assert stats["rank2"] and stats["rank3"] and stats["rank4"]
    print("last direction",dict(sorted(stats.items())))


def digits(u,B):
    out=[]
    while u:
        out.append((u%B) if u>0 else -((-u)%B))
        u=(u-out[-1])//B
    return out or [0]


def conv(a,b):
    ans=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            ans[i+j]+=x*y
    return ans


def val(a,B):
    return sum(x*B**i for i,x in enumerate(a))


def first_layer():
    count=Counter()
    for m in (11,13,25,35,121):
        a,b=next((a,b) for a,b in product(range(m),repeat=2) if (a*a+b*b+1)%m==0)
        c=(1,0,a,b)
        d=(0,1,-b,a)
        for B in (5,10,17):
            for x in range(m):
                w=digits(x,B)
                extra=digits(x-m,B)
                # Two different signed representations of the same integer.
                y=w+[0]
                y[0]-=B
                y[1]+=1
                for t in (w,y):
                    for C,D in ((c,c),(c,d),(d,d)):
                        base=dot(C,D)
                        assert base%m==0
                        for i in range(4):
                            A=conv(digits(C[i],B),t)
                            E=conv(digits(D[i],B),extra)
                            assert val(A,B)==C[i]*x and val(E,B)==D[i]*(x-m)
                            assert max(map(abs,A))<=len(t)*(B-1)*max(map(abs,t))
                        assert val(conv(t,extra),B)*(base//m)==x*(x-m)*base//m
                        count["products"]+=1
    print("first-layer carry-free labels",dict(count))


if __name__=="__main__":
    first_layer()
    lattices()

