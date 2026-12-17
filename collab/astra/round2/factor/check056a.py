"""Small independent finite-field checks of #056 A1--A4. Python 3.10+, stdlib."""
from itertools import product
from math import prod


def plus(P,Q,p,A):
    if P is None or Q is None: return P or Q
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        z=(3*x*x+A)*pow(2*y,-1,p)%p
    else:
        z=(v-y)*pow(u-x,-1,p)%p
    r=(z*z-x-u)%p
    return (r,(z*(x-r)-y)%p)


def orbit(p,A,B,M,P):
    assert (4*A**3+27*B**2)%p
    assert 1+sum((y*y-x**3-A*x-B)%p==0 for y in range(p) for x in range(p))==M
    assert (P[1]**2-P[0]**3-A*P[0]-B)%p==0
    X=[None]
    for _ in range(1,M):X.append(plus(X[-1],P,p,A))
    assert len(set(X))==M and plus(X[-1],P,p,A) is None
    return X


def solve(A,b,p):
    H=[r+[u] for r,u in zip(A,b)]
    pivot=[]
    for j in range(len(A[0])):
        k=len(pivot)
        i=next((i for i in range(k,len(A)) if H[i][j]),None)
        if i is None:continue
        H[k],H[i]=H[i],H[k]
        w=pow(H[k][j],-1,p)
        H[k]=[w*t%p for t in H[k]]
        for a in range(len(A)):
            if a!=k and H[a][j]:
                H[a]=[(u-H[a][j]*v)%p for u,v in zip(H[a],H[k])]
        pivot.append(j)
    s=len(pivot)
    if any(r[-1] for r in H[s:]):return s,None
    c=[0]*len(A[0])
    for i,j in enumerate(pivot):c[j]=H[i][-1]
    assert all(sum(a*z for a,z in zip(c,r))%p==u%p for r,u in zip(A,b))
    return s,c


def matrix(X,p,b,odd):
    n=len(X)
    A=[]
    words=[w for w in product(range(4),repeat=b) if (w.count(2)%2)==odd]
    for i in range(1,n):
        pts=[X[(i<<j)%n] for j in range(b)]
        L=[(1,x,y,x*x%p) for x,y in pts]
        A.append([prod(v[a] for v,a in zip(L,w))%p for w in words])
    return A


def exact():
    p,M=47,59
    X=orbit(p,1,4,M,(44,31))
    h=M//2
    A=matrix(X,p,3,1)
    r,C=solve(A[:h],[1]*h,p)
    assert len(A[0])==28 and r==28 and C is not None
    F=[(1+sum(x*y for x,y in zip(row,C)))*pow(2,-1,p)%p for row in A]
    assert F==[1]*h+[0]*h
    # The odd coefficient tensor plus a constant has three layers of local dimension 4.
    # Use c_bot=V4(Q), r_top=V4(4Q) and middle matrix linear in V4(2Q).
    tensor={w:z for w,z in zip([w for w in product(range(4),repeat=3) if w.count(2)%2],C)}
    for i in range(1,M):
        B=[(1,P[0],P[1],P[0]**2%p) for P in [X[i],X[2*i%M],X[4*i%M]]]
        value=sum(B[2][c]*sum((tensor.get((a,b,c),0)+int(a==b==c==0))*B[1][b] for b in range(4))
                  *B[0][a] for a,c in product(range(4),repeat=2))*pow(2,-1,p)%p
        assert value==F[i-1]
    D=[[1 if a*b%M<=h else p-1 for b in range(1,h+1)] for a in range(1,h+1)]
    assert solve(D,[0]*h,p)[0]==29
    ok=[a for a,row in enumerate(D,1) if solve(A[:h],row,p)[1] is not None]
    assert 1 in ok and len(ok)<h
    print("F47, M=59: odd dimension/rank 28, sign orbit rank 29; solvable sign rows",ok)
    print("Odd coefficients in lexicographic order",C)


def zero_sep():
    p,M=11,17
    X=orbit(p,2,4,M,(0,9))
    h=M//2
    A=matrix(X,p,2,0)
    r,C=solve(A[:h],[Q[1] for Q in X[1:h+1]],p)
    assert r==h and C is not None
    F=[(Q[1]+sum(a*b for a,b in zip(row,C)))%p for Q,row in zip(X[1:],A)]
    assert all(F[:h]) and not any(F[h:]) and 4**2<M
    print("F11, M=17: b=2 zero separator",F,"even coefficients",C)
    p,M=23,31
    pts=[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-5*x-1)%p==0]
    X=orbit(p,5,1,M,pts[0])
    assert all(X[32*i%M][0]==X[i][0] for i in range(1,M))
    assert (pow(4,-5,p)-1)%p==1


if __name__=="__main__":
    assert __debug__
    exact()
    zero_sep()
    print("PASS")
