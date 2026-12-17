"""Independent finite tests for #035 Front 2, standard library + check025."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd
from check025 import field, factors


def rank(A,p):
    v=[list(row) for row in A]
    r=0
    for j in range(len(A[0])):
        k=next((i for i in range(r,len(A)) if v[i][j]%p),None)
        if k is None:
            continue
        v[r],v[k]=v[k],v[r]
        c=pow(v[r][j],-1,p)
        for i in range(r+1,len(A)):
            if a:=v[i][j]%p:
                v[i]=[(x-c*a*y)%p for x,y in zip(v[i],v[r])]
        r+=1
    return r


def rotated(w):
    l=len(w)
    return [[w[(i+j)%l]*w[(i-j)%l] for j in range(l)] for i in range(l)]


def combinatorial():
    n=0
    for l,p in ((3,2),(5,2),(5,3),(7,2),(7,3),(3,7),(5,11)):
        h=(l+1)//2
        data=range(p) if (l,p)!=(5,11) else (0,1,2,3,4)
        for z in product(data,repeat=h):
            if not any(z):
                continue
            s=sum(1 for x in z if x)
            w=list(z)+[0]*(l-h)
            r=rank(rotated(w),p)
            assert s<=r<=h
            if s==h:
                assert r==h
            n+=1
    print("short interval weights",n)

    for l,p in ((3,7),(5,11),(7,29)):
        g=next(x for x in range(2,p) if pow(x,l,p)==1)
        for a,b in product(range(l),repeat=2):
            w=[pow(g,a*j*j+b*j,p) for j in range(l)]
            assert rank(rotated(w),p)==1
            # X Z^(2a) has this projective eigenvector, with the positive sign.
            shifted=[pow(g,2*a*((j-1)%l),p)*w[j-1]%p for j in range(l)]
            assert all(shifted[i]==shifted[0]*w[i]%p for i in range(l))

    # All Fourier factors are nonzero; the fixed leading Hankel block drops rank.
    l,p=13,53
    g=next(x for x in range(2,p) if pow(x,l,p)==1)
    w=[int(i<4) for i in range(l)]
    assert all(sum(b*pow(g,i*k,p) for i,b in enumerate(w))%p for k in range(l))
    a=[w[-4*t%l] for t in range(2*l)]
    assert rank([[a[i+j] for i in range(l)] for j in range(l)],p)==13
    assert rank([[a[i+j] for i in range(4)] for j in range(4)],p)==3
    w=[int(i in (0,1,3)) for i in range(7)]
    assert rank([[w[(j-i)%7] for j in range(7)] for i in range(7)],2)==4
    assert 4 < 7+1-3
    assert len({(i+5*j)%13 for i,j in product(range(4),repeat=2)})==12
    assert sum(x*x for x in (1,-1,5,-5))%13==0
    assert sum((1,-1,5,-5))==0
    print("chirps, Hankel cancellation, char-2 support, GLV coverage, cusp checks passed")


def finite_kernel(p,e,N,l):
    # Characteristic 2 supersingular y^2+y=x^3 over F_32, or characteristic 3
    # ordinary y^2=x^3+u*x^2+B over F_81. Pick a point of full order N.
    q=p**e
    add,mul=field(p,e)
    A=[[add(x,y) for y in range(q)] for x in range(q)]
    M=[[mul(x,y) for y in range(q)] for x in range(q)]
    neg=M[p-1]
    inv=[0]+[row.index(1) for row in M[1:]]
    def plus(*args):
        r=0
        for x in args:r=A[r][x]
        return r
    def times(*args):
        r=1
        for x in args:r=M[r][x]
        return r
    def pw(x,t):
        out=1
        while t:
            if t%2:out=M[out][x]
            x=M[x][x]
            t//=2
        return out
    u=3 if p==3 else 0
    def divs(B,x,y):
        if p==2:
            w2=1
            w3=plus(pw(x,4),x)
            w4=1
        else:
            # b2 = u, b4 = 0, b6 = B, b8 = uB in char 3.
            w2=times(2,y)
            w3=times(u,plus(pw(x,3),B))
            w4=times(w2,plus(times(2,pw(x,6)),times(u,pw(x,5)),times(B,pw(x,3)),
                              times(u,B,pw(x,2)),times(u,u,B,x),neg[pw(B,2)]))
        seed=[0,1,w2,w3,w4]
        @lru_cache(None)
        def w(i):
            if i<=4:return seed[i]
            a=i//2
            if i%2:
                return plus(times(w(a+2),pw(w(a),3)),neg[times(w(a-1),pw(w(a+1),3))])
            return times(w(a),inv[w2],plus(times(w(a+2),pw(w(a-1),2)),
                                          neg[times(w(a-2),pw(w(a+1),2))]))
        return w
    fib=[[] for _ in range(q)]
    for y in range(q):
        fib[plus(pw(y,2),y if p==2 else 0)].append(y)
    for B in ([0] if p==2 else range(1,q)):
        pts=[(x,y) for x in range(q) for y in fib[plus(pw(x,3),times(u,x,x),B)]]
        if len(pts)+1!=N:continue
        for x,y in pts:
            w=divs(B,x,y)
            if all(w(N//d) for d in factors(N)):
                assert w(N)==0
                break
        else:continue
        break
    else:raise AssertionError((p,e,N))
    assert gcd(q-1,N)==1
    rho=times(pw(w(N+1),2),w(2),inv[w(N+2)])
    chi=times(w(N+1),inv[rho])
    nu=times(rho,pw(inv[chi],(N-1)//2))
    s=pw(nu,pow(N,-1,q-1))
    def f(t):
        return times(w(t),pw(inv[s],t*t))
    assert all(f(j)==f(j+N) for j in range(2*N))
    vals=[f(j) for j in range(N)]
    def rk(mat):
        r=0
        for j in range(N):
            k=next((i for i in range(r,N) if mat[i][j]),None)
            if k is None:continue
            mat[r],mat[k]=mat[k],mat[r]
            base=mat[r]
            c=inv[base[j]]
            for i in range(r+1,N):
                if a:=mat[i][j]:
                    row=M[neg[times(a,c)]]
                    mat[i]=[A[u][row[v]] for u,v in zip(mat[i],base)]
            r+=1
        return r
    results=[]
    for L in range(1,l+1):
        h=[plus(*(vals[(a+(N//l)*j)%N] for j in range(L))) for a in range(N)]
        K=[[times(h[(a+b)%N],h[(a-b)%N]) for b in range(N)] for a in range(N)]
        expected=2*rank(rotated([int(j<L) for j in range(l)]),p)
        assert rk(K)==expected,(p,e,l,L,expected)
        results.append(expected)
    print("F",q,"order",N,"kernel test at",(B,x,y),"ell",l,"ranks",results)


def flags():
    n=0
    for r,u,v in ((9,(1,0,1,4),(0,1,-4,1)),(25,(1,0,7,0),(0,1,0,7)),
                  (35,(1,0,3,5),(0,1,-5,3))):
        assert all(sum(x*y for x,y in zip(a,b))%r==0 for a,b in product((u,v),repeat=2))
        a,b=factors(r)
        assert a*b==r
        # Direct enumeration of all pairings with u,v, including repeated factors.
        count=Counter()
        for z in product(range(r),repeat=4):
            j=sum(x*y for x,y in zip(u,z))%r
            k=sum(x*y for x,y in zip(v,z))%r
            count[1]+=int((b*j)%r==0)
            count[2]+=int(j==0)
            count[3]+=int(j==0 and (b*k)%r==0)
            count[4]+=int(j==k==0)
        for i,size in enumerate((a,r,a*r,r*r),1):
            assert count[i]*size==r**4
            n+=1
    print("flag duality checks",n)


if __name__=="__main__":
    combinatorial()
    finite_kernel(2,5,33,11)
    finite_kernel(3,4,77,7)
    finite_kernel(3,4,77,11)
    flags()

