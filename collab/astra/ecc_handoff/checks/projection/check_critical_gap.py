"""All critical subsets at fixed small cyclic orders, with subset dynamic programming."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial


def check(N, forbid_opposites):
    full=(1<<N)-1
    m=max(i for i in range(N+1) if comb(i,2)<=N)
    r=N-comb(m,2)
    d=4 if forbid_opposites else 2
    assert m>d
    sums=[0]*(full+1)
    gap=[0]*(full+1)
    # Every possible unordered pair is included exactly when its later endpoint enters.
    for a in range(1,full+1):
        low=a&-a
        u=low.bit_length()-1
        b=a^low
        out=sums[b]
        while b:
            bit=b&-b
            v=bit.bit_length()-1
            if not forbid_opposites or (2*(u-v))%N:
                out|=1<<((u+v)%N)
            b^=bit
        sums[a]=out
        gap[a]=min(comb(bin(a).count("1"),2),N)-bin(out).count("1")
    assert sums[full]==full

    # q_min(A) and q_sum(A) count all prefixes up to and including A.
    # h_min(A) and h_sum(A) count extra cost strictly after A.
    q_min=[0]*(full+1)
    q_sum=[0]*(full+1)
    h_min=[0]*(full+1)
    h_sum=[0]*(full+1)
    for a in range(1,full+1):
        k=bin(a).count("1")
        if k>m:continue
        b=a
        opt=N*N
        acc=0
        while b:
            bit=b&-b
            opt=min(opt,q_min[a^bit])
            acc+=q_sum[a^bit]
            b^=bit
        q_min[a]=gap[a]+opt
        q_sum[a]=factorial(k)*gap[a]+acc
    for a in range(full-1,0,-1):
        k=bin(a).count("1")
        if k<m:continue
        b=full^a
        opt=N*N
        acc=0
        while b:
            bit=b&-b
            v=a|bit
            opt=min(opt,gap[v]+h_min[v])
            acc+=gap[v]*factorial(N-k-1)+h_sum[v]
            b^=bit
        h_min[a]=opt
        h_sum[a]=acc

    a=F(2*m-1,2)
    best=N*N
    count=0
    best_set=None
    for mask in range(1,full+1):
        if bin(mask).count("1")!=m:continue
        count+=1
        D=gap[mask]
        H=q_min[mask]+h_min[mask]
        mean=F(q_sum[mask],factorial(m))+F(h_sum[mask],factorial(N-m))
        # Compare the radical expression by twice squaring positive quantities.
        x,y=a*a+2*D,a*a-2*D
        z=(3*H+2*a**3)**2-x**3-y**3
        assert z>=0 and z*z>=4*(x*y)**3
        assert H>=F(D*D,a)+F(D**4,4*a**5)
        assert mean<=F((m+1)*D,3)+F((r+D)*N,m-d)
        assert H>=F(N,4)-F(13*m,8)
        A=tuple(i for i in range(N) if mask>>i&1)
        b=[0]*N
        for i,j in combinations(A,2):
            if not forbid_opposites or (2*(i-j))%N:
                b[(i+j)%N]+=1
        exact=F(D,3)
        for c in b:
            if c>=2:
                exact-=F(2,3)-F(4**c*factorial(c)**2,factorial(2*c+1))
        assert F(q_sum[mask],factorial(m))==(m+1)*exact
        if not forbid_opposites:
            h=1+int(N%2==0)
            energy=sum(comb(v,2) for v in b)
            assert q_min[mask]>=energy
            assert H>=F(N,4)-F((3+5*h)*m,8)+F((4*h-6)*r,8)+F(1,2)+F((r-1)**2,2*(N-1))
            maxdiff=max(sum((i+z)%N in A for i in A) for z in range(1,N))
            assert maxdiff*(maxdiff-3)<=4*D
            E=2*energy
            assert 4*E**2<=m*(2*max(b)*E+maxdiff*D**2)
        if H<best:
            best,best_set=H,A
    return count, best, best_set


def stable_example():
    cases=[
        (13,(0,1,4,12,9,7,2,3,5,6,8,10,11)),
        (21,(1,3,7,20,18,14,0,2,4,5,6,8,9,10,11,12,13,15,16,17,19)),
    ]
    for N,order in cases:
        assert sorted(order)==list(range(N))
        m=max(i for i in range(N+1) if comb(i,2)<=N)
        seen=set()
        seq=[]
        for i,z in enumerate(order):
            seen.update((z+x)%N for x in order[:i])
            seq.append(len(seen))
        D=comb(m,2)-seq[m-1]
        L=F(m+1)-F(comb(m+1,3),N)
        et=F(sum(N-x for x in [0]+seq[:-1]),N)
        print("fixed order",N,"critical size",m,"D",D,"L",L,"mean",et,"slack",et-L)
        assert et-L>=F(D*D,N*F(2*m-1,2))


if __name__=='__main__':
    total=0
    for N in range(10,17):
        for forbid in ([False,True] if N%2==0 else [False]):
            count,best,A=check(N,forbid)
            print("N",N,"antipodes excluded",forbid,"subsets",count,"min N*slack",best,"example",A)
            total+=count
    print("all critical subsets checked",total)
    stable_example()
