"""Exact direct four-label vs projected rank-eight odd Tate series.
Requires only the two local checker modules. Run python -B check_genus8_theta.py.
"""
from itertools import product
from functools import lru_cache
from random import Random
from check_genus8 import pencil, rows_small, dot, G
from check_reciprocal import Field

rng = Random(81009)


def check(p,dim,m,r,D,x):
    f=Field(p,dim)
    assert (f.q-1)%(m*r)==0 and r>G
    root=next(t for t in range(1,m) if (t*t+D)%m==0)
    e,b,u=pencil(m,x,D,root)
    rows=rows_small(m,u)
    add=(lambda a,b:a^b) if p==2 else lru_cache(1<<18)(f.add)
    mul=f.mul
    order=m+1
    half=pow(2,-1,r)

    def zeta(t,k):
        return f.exp[(k%t)*((f.q-1)//t)]

    def theta(w,a,scale=1):
        # Ignore the common choice of sign for the probe point.
        coeff=[0]*(order+1)
        for n in range(1,order+3,2):
            j=(n*n-1)//8*scale
            if j>order:
                break
            for v in (n,-n):
                c=mul(zeta(r,v*half*a*m),zeta(m,((v+m)//2)*w))
                if ((v-1)//2)%2:
                    c=f.neg[c]
                coeff[j]=add(coeff[j],c)
        return tuple(coeff)

    def conv(a,b):
        c=[0]*(order+1)
        for i,v in enumerate(a):
            if not v:
                continue
            for j in range(order+1-i):
                if b[j]:
                    c[i+j]=add(c[i+j],mul(v,b[j]))
        return tuple(c)

    shifts=[tuple(dot(t,col)%m for col in zip(*u)) for t in product(range(m),repeat=4)]
    assert len(set(shifts))==m**4

    def full(z):
        tab=[[theta(j,a) for j in range(m)] for a in z]
        pair=[]
        for i in range(0,G,2):
            pair.append([conv(tab[i][j],tab[i+1][k]) for j,k in product(range(m),repeat=2)])
        total=[0]*(order+1)
        for w in shifts:
            a,b,c,d=[table[j*m+k] for table,j,k in zip(pair,w[::2],w[1::2])]
            value=conv(conv(a,b),conv(c,d))
            for i,v in enumerate(value):
                if v:
                    total[i]=add(total[i],v)
        return total

    def split(z):
        # In the restricted lattice, n=Rows^t w. Each odd w_i has the
        # same support sign up to one common sign determined by row sums.
        common=1
        if (sum(sum(row)-1 for row in rows)//2)%2:
            common=f.neg[1]
        common=mul(common,pow(m,4,p))
        ans=[0]*(order+1)
        ans[m-1]=common
        for row in rows:
            ans=conv(ans,theta(0,dot(row,z),m))
        return list(ans)

    # Force one point on a known hyperplane, then one outside all eight.
    z=[rng.randrange(r) for _ in range(G)]
    t=next(i for i,c in enumerate(rows[0]) if c%r)
    z[t]=(z[t]-dot(rows[0],z)*pow(rows[0][t],-1,r))%r
    assert not any(split(z)) and not any(full(z))
    while any(dot(v,z)%r==0 for v in rows):
        z=[rng.randrange(r) for _ in range(G)]
    direct=full(z)
    assert direct==split(z) and not any(direct[:m-1]) and direct[m-1]
    print(f"GF({f.q}) order={m} D={D} r={r} labels={2*m**4} first={m-1} "
          f"leading={direct[m-1]} zero_probe=exact")


if __name__=="__main__":
    assert __debug__
    for params in [(2,10,3,11,2,1),(2,8,5,17,1,2),(3,6,7,13,3,2),
                   (2,12,9,13,2,4),(2,8,15,17,11,6)]:
        check(*params)
    print("PASS")

