"""Independent arithmetic checks for #025, Theorems 1 and 2.
No input files and no dependencies outside the Python 3.10 standard library.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product,combinations
from math import factorial,gcd,isqrt

stats=Counter()


def dot(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))


def sq(v):
    return dot(v,v)


def mass():
    aut=(2**12*factorial(12),2**11*factorial(12),696729600*2**4*factorial(4))
    m=[F(1,z) for z in aut]
    shares=[x/sum(m) for x in m]
    assert shares==[F(3,31),F(6,31),F(22,31)]
    # Uniform maximal ternary isotropic planes have a different law.
    lines=[]
    for support in combinations(range(12),3):
        for signs in product((1,-1),repeat=2):
            v=[0]*12
            for i,a in zip(support,(1,)+signs):
                v[i]=a
            lines.append(tuple(v))
    assert len(lines)==880
    hist=Counter(sum(dot(v,w)%3==0 for v in lines)-1 for w in lines)
    assert hist==Counter({390:880})
    Ek=F(len(lines),3**5+1)
    Ekk=Ek*390/(3**4+1)
    prob_Z=(Ekk-3*Ek)/96
    prob_E=(Ek-12*prob_Z)/4
    probs=(prob_Z,1-prob_Z-prob_E,prob_E)
    planes=2
    for i in range(1,6):
        planes*=3**i+1
    assert all((v*planes).denominator==1 and v>0 for v in probs)
    assert probs[0]!=shares[0]
    print("rank12 masses",shares,"uniform ternary planes",probs,"counts",[int(v*planes) for v in probs])


def golay():
    # Paley conference on P¹(F5) with a Legendre-symbol finite block.
    P=[[int(a!=b) if min(a,b)==-1 else
        (0 if a==b else 1 if (a-b)%5 in (1,4) else -1)
        for a in range(-1,5)] for b in range(-1,5)]
    assert all(dot(u,v)==5*int(i==j) for i,u in enumerate(P) for j,v in enumerate(P))
    histogram=Counter()
    for x in product((-1,0,1),repeat=6):
        y=tuple((dot(x,t)+1)%3-1 for t in zip(*P))
        histogram[sq(x+y)]+=1
    assert histogram==Counter({0:1,6:264,9:440,12:24})
    print("Golay complete weights",dict(histogram))


def oct_left(a):
    # Table using oriented Fano lines, independently of quaternion doubling.
    rows=[[0]*8 for _ in range(8)]
    rows[0][0]=a[0]
    for i in range(1,8):
        rows[i][0]=a[i]
        rows[0][i]=-a[i]
        rows[i][i]=a[0]
    for triple in ((1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)):
        for pos in range(3):
            i,j,k=triple[pos:]+triple[:pos]
            rows[k][j]=a[i]
            rows[k][i]=-a[j]
    assert all(dot(u,v)==sq(a)*int(i==j) for i,u in enumerate(rows) for j,v in enumerate(rows))
    return rows


def sphere(B,d):
    if not d:
        yield ()
        return
    for j in range(-isqrt(B),isqrt(B)+1):
        for v in sphere(B-j*j,d-1):
            yield (j,)+v


def octonions():
    for m,a in [(3,(1,)*8),(5,(1,)*6+(2,2)),(7,(1,)*4+(2,)*4),(11,(1,)*5+(3,)*3)]:
        rows=oct_left(a)
        assert (sq(a)+1)%m==0
        count=0
        for v in sphere(m,8):
            if not any(v):
                continue
            y=tuple((dot(v,t)+m//2)%m-m//2 for t in zip(*rows))
            assert (sq(y)+sq(v))%m==0 and sq(y)+sq(v)>m
            count+=1
        print("octonion",m,"first halves checked",count)
        stats["octalar"]+=count


def mult(a,b):
    r,i,j,k=a
    x,y,z,w=b
    return (r*x-i*y-j*z-k*w,r*y+i*x+j*w-k*z,r*z-i*w+j*x+k*y,r*w+i*z-j*y+k*x)


@cache
def three(z):
    for a in range(isqrt(z)+1):
        for b in range(isqrt(z-a*a)+1):
            c=isqrt(z-a*a-b*b)
            if a*a+b*b+c*c==z:
                return (a,b,c)


@cache
def four(z):
    for a in range(isqrt(z)+1):
        v=three(z-a*a)
        if v is not None:
            return (a,)+v


def ternary(coeff,x,M):
    # Input is a primitive isotropic vector. Either produce a quaternion or
    # a proper factor. No factorization is used by this conversion.
    assert sum(t*y*y for t,y in zip(coeff,x))%M==0 and gcd(M,*x)==1
    for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
        a,b,c=coeff[i],coeff[j],coeff[k]
        t=three(a*b)
        if t is None:
            continue
        if x[k]%M:
            if (f:=gcd(x[k],M))>1:
                assert 1<f<M
                stats["split"]+=1
                return
            # norm((a*x_i, t*x_j)) = -a*c*x_k².
            u=(a*x[i],)+tuple(z*x[j] for z in t)
            v=mult(u,four(a*c))
            den=a*c*x[k]
            stats["generic"]+=1
        else:
            # a x_i² + b x_j² = 0 implies x_j is a unit.
            v=tuple(a*x[i]*z for z in four(a*b))
            den=a*b*x[j]
            stats["zero_last"]+=1
        assert gcd(den,M)==1
        w=tuple(z*pow(den,-1,M)%M for z in v)
        assert sq(w)%M==M-1
        return
    raise AssertionError("all three pair products cannot be three-square obstructions")


def forms():
    # Fixed P vs. variable modulus. diag(1,1,1,2) has nonsquare determinant.
    for M in (17,17**2,17**3):
        i=next(a for a in range(M) if (a*a+1)%M==0)
        j=next(a for a in range(M) if (a*a+2)%M==0)
        assert (1+i*i)%M==0 and (j*j+2)%M==0
    # Row-graph orientation counterexample.
    B=((1,-4),(2,1))
    g=lambda u,v:(u[0]*v[0]+2*u[1]*v[1])%5
    columns=list(zip(*B))
    assert (g(B[0],B[0])+1)%5!=0 and (g(columns[0],columns[0])+1)%5==0
    for a,b,c in product(range(1,16),repeat=3):
        assert any(three(q) for q in (a*b,a*c,b*c))
    for M in (5,7,9,11,13,15,21,25,35,45,49,55,65,77):
        for a,b in product(range(1,13),repeat=2):
            if gcd(a*b,M)>1:
                continue
            pairs=[(u,v) for u,v in product(range(M),repeat=2) if (1+b*(u*u+a*v*v))%M==0]
            assert pairs
            for u,v in pairs:
                r=(1,0,u,v)
                s=(0,1,-a*v,u)
                C=(1,a,b,a*b)
                assert all(sum(i*j*k for i,j,k in zip(w,t,C))%M==0 for w in (r,s) for t in (r,s))
                ternary((1,b,a*b),(1,u,v),M)
                stats["graphs"]+=1
            if (v:=next((v for v in range(M) if (v*v+a)%M==0),None)) is not None:
                # Nongraph plane: (v,1,0,0),(0,0,v,1).
                assert gcd(v,M)==1
                t=-pow(b,-1,M)%M
                u0=(1+t)*pow(2,-1,M)%M
                v0=(1-t)*pow(2*v,-1,M)%M
                assert (1+b*(u0*u0+a*v0*v0))%M==0
                stats["nongraph"]+=1
    assert stats["split"] and stats["zero_last"] and stats["nongraph"]
    print(dict(stats))


if __name__=="__main__":
    assert __debug__
    mass()
    golay()
    octonions()
    forms()
    print("PASS")

