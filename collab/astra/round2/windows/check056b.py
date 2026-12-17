"""Small exact checks for the shell incidence and formal phase-rank proof."""
from itertools import product
from math import isqrt
from collections import defaultdict

def rank(a,p):
    b=[list(row) for row in a]
    m=len(b)
    r=0
    for j in range(len(b[0])):
        i=next((i for i in range(r,m) if b[i][j]%p),None)
        if i is None:continue
        b[i],b[r]=b[r],b[i]
        inv=pow(b[r][j],-1,p)
        b[r]=[x*inv%p for x in b[r]]
        for i in range(r+1,m):
            c=b[i][j]
            if c%p:b[i]=[(x-c*y)%p for x,y in zip(b[i],b[r])]
        r+=1
    return r

def four(j):
    return next(v for v in product(range(isqrt(j)+1),repeat=4) if sum(x*x for x in v)==j)
def states(A,J):
    R=isqrt(J)
    return [(v*v+w*w,v+A*w) for v,w in product(range(-R,R+1),repeat=2) if v*v+w*w<=J]
def incidence(A,J,k):
    B=A*A+1
    assert J*64<=B*B
    data=states(A,J)
    # One-coordinate count. Tensor the remaining coordinates using convolution of the norm tuples.
    table=defaultdict(lambda:defaultdict(int))
    for seq in product(data,repeat=k):
        y=sum(t*B**l for l,(_,t) in enumerate(seq))
        js=tuple(j for j,t in seq)
        table[y][js]+=1
    labels=sorted(product(range(J+1),repeat=k),key=lambda z:z[::-1])
    seen=set()
    for target in labels:
        ws=[four(j) for j in target]
        axis=tuple(A*sum(B**l*w[i] for l,w in enumerate(ws)) for i in range(4))
        assert axis not in seen
        seen.add(axis)
        d={(0,)*k:1}
        for y in axis:
            t=defaultdict(int)
            for a,ca in d.items():
                for b,cb in table[y].items():
                    c=tuple(i+j for i,j in zip(a,b))
                    if max(c)<=J:t[c]+=ca*cb
            d=t
        assert d[target]==1
        assert all(j[::-1]>=target[::-1] for j in d)
    print("unit triangular",A,B,k,J,len(seen))

def tensor(A,J,k,p,z,pair=False):
    B=A*A+1
    assert J*64<=B*B
    data=states(A,J)
    L=B**(2*k+1)
    coeff=defaultdict(int)
    for seq in product(data,repeat=2*k):
        js=tuple(j for j,t in seq)
        q=tuple(t for j,t in seq)
        raw=sum(t*B**l for l,t in enumerate(q))
        assert abs(raw)<L and 0<=raw+(raw<0)*L<L
        expo=sum((q[i]+q[i+k])**2 for i in range(k)) if pair else raw**2
        coeff[js]=(coeff[js]+pow(z,expo,p))%p
    # Square twice in the truncated polynomial ring to get exactly 4 rows.
    for _ in range(2):
        nxt=defaultdict(int)
        for a,x in coeff.items():
            for b,y in coeff.items():
                c=tuple(i+j for i,j in zip(a,b))
                if max(c)<=J:nxt[c]=(nxt[c]+x*y)%p
        coeff=nxt
    labels=list(product(range(J+1),repeat=k))
    return [[coeff[a+b] for b in labels] for a in labels]

def test():
    for A,J,k in ((4,4,1),(4,4,2),(4,2,3),(6,12,2)):
        incidence(A,J,k)
    p=1009
    r=next(r for r in range(2,p) if pow(r,3,p)==1)
    for A,J,k in ((4,4,1),(4,4,2),(4,1,3)):
        d=(J+1)**k
        for pair in (False,True):
            mat=tensor(A,J,k,p,11,pair=pair)
            got=rank(mat,p)
            print("formal specialization B,J,k,p,pair,size,rank",A*A+1,J,k,p,pair,d,got)
            assert got==d
            if pair and k>1:
                t1=tensor(A,J,1,p,11,pair=True)
                labels=list(product(range(J+1),repeat=k))
                for i,u in enumerate(labels):
                    for j,v in enumerate(labels):
                        a=1
                        for x,y in zip(u,v):a=a*t1[x][y]%p
                        assert mat[i][j]==a
        low=rank(tensor(A,J,k,p,r),p)
        print("active cubic root specialization rank",low)
        assert low<=5
        if d>5:assert low<d
    # Nonzero DFT at full rank need not make every frequency block full.
    assert rank([[int(i==j) for j in range(9)] for i in range(9)],p)==9
    print("PASS")

if __name__=="__main__":
    assert __debug__
    test()
