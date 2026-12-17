"""Finite CF checks for pell.md. Python 3.10+ only, exact small-input testing.
The test alone keeps full convergents and trial-divides. The proposed algorithm need not.
"""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt

stats=Counter()


def jacobi(a,n):
    assert n>0 and n%2
    a%=n
    v=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                v=-v
        if n%4==a%4==3:
            v=-v
        a,n=n%a,a
    return v if n==1 else 0


def prime(n):
    return n>=2 and all(n%j for j in range(2,isqrt(n)+1))


@lru_cache(None)
def gauss(d):
    for a in range(isqrt(d)+1):
        b=isqrt(d-a*a)
        if a*a+b*b==d: return a,b
    raise AssertionError(d)


def convergents(D,R,cap):
    s=isqrt(D)
    assert s*s<D
    m,f,a=0,1,s
    A,B,C,E=0,1,1,0
    p0,p1=0,1
    for i in range(cap):
        A,B=B,A+a*B
        C,E=E,C+a*E
        p0,p1=p1,(p0+a*p1)%R
        m=f*a-m
        assert (D-m*m)%f==0
        f=(D-m*m)//f
        a=(s+m)//f
        t=f*(-1)**(i+1)
        assert B*B-D*E*E==t
        assert gcd(B,E)==1 and p1==B%R
        yield i,t,p1,B,E
        if t==1: return
    raise ArithmeticError("cap")


def check_case(R,d,cap=50000):
    assert R%2 and R>16*d and isqrt(R)**2!=R
    assert (d==1 and R%8!=7) or (R%8==7 and prime(d) and d%8==5 and jacobi(d,R)==-1)
    recovered=[]
    for i,t,z,x,y in convergents(R*d,R,cap):
        if t in (-d,-2*d):
            a,b=gauss(-t)
            h=pow(-t,-1,R)
            u,v=z*a*h%R,z*b*h%R
            assert (u*u+v*v+1)%R==0
            recovered.append((i,t,u,v))
        if t==1:
            g=gcd(z-1,R)
            h=gcd(z+1,R)
            assert g*h==R and gcd(g,h)==1
            if 1<g<R:
                stats["split"]+=1
                if recovered: stats["earlier_negative_and_split"]+=1
                return i+1,("split",g,h)
            assert h==R and recovered
            K=1 if R%8 in (1,5) else 2
            assert any(T==-K*d for _,T,_,_ in recovered)
            assert (y%2)==K-1
            assert ((x-1)*K//2)%d==0
            V=isqrt((x-1)*K//(2*d))
            U=isqrt((x+1)*K//(2*R))
            assert (x-1)*K==2*d*V*V and (x+1)*K==2*R*U*U
            assert R*U*U-d*V*V==K
            assert (d*V)**2-R*d*U*U==-K*d and U<y
            assert any(T==-K*d and (d*V)%R==X for _,T,X,_,_ in 
                       convergents(R*d,R,i+1))
            stats["target_%d_mod8"%(R%8)]+=1
            return i+1,("norm",*recovered[0])
    raise AssertionError("fundamental")


def check_bad_plus_two():
    examples=[]
    for R in range(23,5000,8):
        if prime(R): continue
        vals=list(convergents(R,R,10000))
        if vals[-1][2]==1 and all(t not in (-1,-2) for _,t,*_ in vals):
            assert any(t==2 for _,t,*_ in vals)
            stats["bare_7_trap"]+=1
            if len(examples)<4:
                examples.append((R,[t for _,t,*_ in vals][:16]))
    print("Unmodified +2 traps",examples)


def bound_test():
    for a in range(3,42):
        D=a*a-1
        for q in range(1,400):
            p=isqrt(D*q*q)
            assert D*q*q-p*p>=2*(a-1)
            stats["negative_gap"]+=1


def crt_join(a,b):
    assert gcd(a[0],b[0])==1
    g,x,y=a
    h,z,w=b
    return (g*h,x+g*((z-x)*pow(g,-1,h)%h),y+g*((w-y)*pow(g,-1,h)%h))


def full_small(R):
    if R<=500 or prime(R):
        # Test-only exhaustive first coordinate and quadratic residue table.
        sq={j*j%R:j for j in range(R)}
        z=next((R,a,sq[(-1-a*a)%R]) for a in range(R) if (-1-a*a)%R in sq)
    elif isqrt(R)**2==R:
        g=isqrt(R)
        _,x,y=full_small(g)
        w=(1+(1+x*x+y*y)*pow(2,-1,R))%R
        z=(R,x*w%R,y*w%R)
        stats["square_lift"]+=1
    else:
        d=1 if R%8!=7 else next((s for s in range(5,R//16+1,8) if
                                 prime(s) and jacobi(s,R)==-1),None)
        if not d:
            stats["tiny_no_auxiliary"]+=1
            return None
        _,res=check_case(R,d)
        if res[0]=="split":
            a=full_small(res[1])
            b=full_small(res[2])
            if a is None or b is None: return None
            z=crt_join(a,b)
        else:
            z=(R,res[-2],res[-1])
    m,x,y=z
    assert m==R and (x*x+y*y+1)%R==0
    return z


if __name__=="__main__":
    assert __debug__
    maxstep=(0,0,0)
    for R in range(17,10000,2):
        if isqrt(R)**2==R: continue
        ds=[1] if R%8!=7 else [t for t in range(5,min(R//16+1,110),8)
                                if prime(t) and jacobi(t,R)==-1]
        for d in ds[:3]:
            steps,out=check_case(R,d)
            maxstep=max(maxstep,(steps,R,d))
            if d>1: stats["auxiliary"]+=1
            if not prime(R) and out[0]=="norm":
                stats["composite_norm"]+=1
    print("Max tested CF length, residue, multiplier",maxstep)
    for R in range(501,7000,2):
        if full_small(R): stats["recursive_checked"]+=1
    check_bad_plus_two()
    bound_test()
    print("PASS",dict(sorted(stats.items())))
