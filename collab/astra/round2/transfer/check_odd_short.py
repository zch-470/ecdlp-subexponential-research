"""Independent exact toy checks of odd_short.md.
No external packages. Small groups by enumeration, integer LLL with Fraction.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt,lcm,prod
from check025 import factors,prime,norm,mul,conj


def centered(x,m):
    return (x+m//2)%m-m//2


def dot(v,u):
    return sum(i*j for i,j in zip(v,u))


def sub(v,x,u):
    return [i-x*j for i,j in zip(v,u)]


def gs(A):
    G=[]
    for a in A:
        v=list(map(F,a))
        for g in G:v=sub(v,dot(v,g)/dot(g,g),g)
        assert dot(v,v)>0
        G.append(v)
    return G


def reduce_basis(m,v):
    assert v[0]==1
    d=len(v)
    A=[[m]+[0]*(d-1)]+[[-v[i]]+[int(i==j) for j in range(1,d)] for i in range(1,d)]
    k=1
    while k<d:
        G=gs(A)
        for i in range(k-1,-1,-1):
            A[k]=sub(A[k],round(dot(A[k],G[i])/dot(G[i],G[i])),A[i])
        G=gs(A)
        a,g=G[k],G[k-1]
        if dot(a,a)*4*dot(g,g)+4*dot(A[k],g)**2 < 3*dot(g,g)**2:
            A[k],A[k-1]=A[k-1],A[k]
            k=max(1,k-1)
        else:k+=1
    G=gs(A)
    assert prod(dot(g,g) for g in G)==m*m
    assert all(dot(a,v)%m==0 for a in A)
    assert all(2*dot(a,a)>=dot(b,b) for a,b in zip(G[1:],G))
    y=[x/dot(G[-1],G[-1]) for x in G[-1]]
    c=y[0]*m
    assert c.denominator==1
    assert all((a-c*b/m).denominator==1 for a,b in zip(y,v))
    return A,G,int(c)%m


def near(m,v,t,A,G):
    a=[t]+[0]*(len(v)-1)
    for b,g in zip(A[::-1],G[::-1]):
        a=sub(a,round(dot(a,g)/dot(g,g)),b)
    assert dot(v,a)%m==t%m
    assert 4*dot(a,a)<=sum(dot(g,g) for g in G)
    return a


def one_direction(m,c,Z,R,T):
    entries=[]
    D=1
    for z in Z:
        ok=[j for j in range(1,R+1) if abs(centered(c*z*j,m))<=2*T]
        if not ok:return z,'direct'
        j=ok[0]
        rho=F(round(F(c*z*j,m)),j)
        assert abs(F(c*z,m)-rho)<=F(2*T,m)
        if D%rho.denominator:
            D=lcm(D,rho.denominator)
            entries.append((rho,z))
        if D>R:break
    if D<=R:
        g=gcd(m,D*c)
        assert all(abs(centered(D*c*z,m))<=2*T*R for z in Z)
        assert g<=abs(c)*R
        return None,'thin'
    r,v=F(0),0
    for rho,z in entries:
        d=lcm(rho.denominator,r.denominator)
        a=next(j for j in range(d) if (r+j*rho).denominator==d)
        r+=a*rho
        v+=a*z
    assert r.denominator==D
    return v%m,'combine'


def small(m,V,T):
    return {c%m for c in range(-T,T+1) if all(abs(centered(c*z,m))<=T for z in V)}


def dual_toy(stats):
    for c in (1,2,3,4):
        for R in range(3,9):
            T=c*R*R
            m=2*c*(10*T*R**5+1)
            V=[1]
            for K in ([2],[2,R if R%2 else R-1],[R+1]):
                Z=[round(F(m,c*q)) for q in K]
                v,kind=one_direction(m,c,Z,R,T)
                stats['dual '+kind]+=1
                if v is None:continue
                assert all(abs(centered(j*c*v,m))>2*T for j in range(1,R+1))
                A=small(m,V,T)
                C=small(m,V,2*T)
                B=small(m,V+[v],T)
                hist=Counter((x+j*c)%m for x in B for j in range(R+1))
                assert max(hist.values())==1 and set(hist)<=C
                assert len(B)*(R+1)<=len(C)<=4**len(V)*len(A)
                stats['dual nonunit']+=gcd(c,m)>1
    # Trigger several exact primal/dual switches at small arbitrary scales.
    for m in (10007,104729,360360,67280421310721):
        V=[1]
        for _ in range(7):
            A,G,c=reduce_basis(m,V)
            for z in (0,m-1,m//2,m//5):near(m,V,z,A,G)
            if max(dot(g,g) for g in G)<64:break
            assert c and all(abs(centered(c*v,m))**2*dot(G[-1],G[-1])<=m*m for v in V)
            z=round(F(m,4*abs(centered(c,m))))
            if z==0 or z in V:break
            V.append(z)
            stats['dual LLL steps']+=1


def order(x,s):
    assert 0<x<s
    r=s-1
    for p in factors(s-1):
        if r%p==0 and pow(x,r//p,s)==1:r//=p
    return r


def generate(s,L):
    w=1
    e=[]
    d=1
    for a in L:
        D=lcm(d,order(a,s))
        j=next(j for j in range(D+1) if order(w*pow(a,j,s)%s,s)==D)
        assert j<2*4**len(set(factors(D)))
        e.append(j)
        w=w*pow(a,j,s)%s
        d=D
    T={pow(w,j,s):j for j in range(d)}
    assert prod(pow(a,i,s) for a,i in zip(L,e))%s==w
    assert set(L)<=T.keys() and len(T)==d
    return T,e


def pair_count(s,T):
    m=len(T)
    I=(s-1)//m
    N=0
    first=None
    for K,h in enumerate(T,1):
        k=(-1-h)%s
        N+=k in T
        if first is None and k in T:first=(h,k)
        err=N*I*(s-1)-K*(s-2)
        assert err**2<=((2+m.bit_length())*I*(s-1))**2*s
    return first


def half(s,m):
    assert m%2 and (s-1)//m==((s-1)&(1-s))
    c=0
    for j in range((s*s).bit_length()):
        assert (s*s-1)%(2**(j+2))==0
        a=(c+2)%s
        assert a
        if pow(a,m,s)!=1:return j,c
        x=pow(a,(m+1)//2,s)
        assert (x*x-a)%s==0 and pow(x,m,s)==1
        c=x
    raise AssertionError()


def telescope(s,w,m,r):
    assert m%r==0 and m%2
    A=next((j for j in range(1,r) if pow(2,j,r)==r-1),None)
    if A is None:return None
    t=pow(w,m//r,s)
    def interval(a,b):
        x=1-pow(t,pow(2,b,r),s)
        y=1-pow(t,pow(2,a,r),s)
        return x*pow(y,-1,s)%s
    a,b=0,A
    while b-a>1:
        mid=(a+b)//2
        assert interval(a,b)==interval(a,mid)*interval(mid,b)%s
        if order(interval(a,mid),s)%2==0:b=mid
        else:a=mid
    h=pow(t,pow(2,a,r),s)
    assert interval(a,b)==(1+h)%s and order(interval(a,b),s)%2==0
    return h


def omult(x,y,B):
    a,b=x[:4],x[4:]
    c,d=y[:4],y[4:]
    left=sub(mul(a,c),1,mul(conj(d),b))
    right=sub(mul(d,a),-1,mul(b,conj(c)))
    z=tuple(j%B for j in left+right)
    assert (norm(z)-norm(x)*norm(y))%B==0
    return z


def ocinv(x,B):
    inv=pow(norm(x),-1,B)
    z=tuple(x[i]*inv*(-1 if i else 1)%B for i in range(8))
    assert norm(z)*norm(x)%B==1
    return z


def root(B,s,primes):
    u=0
    for p,d in primes:
        r=next(t for x in range(2,p) if (t:=pow(x,(p-1)*d//p//s,d))%p!=1)
        u+=r*(B//d)*pow(B//d,-1,d)
    u%=B
    assert gcd(u-1,B)==1 and pow(u,s,B)==1
    return u


def qword(b,X,B,s):
    z=pow(X,(s+1)//2,B)
    if b==2:q=(1,z,0,0)
    elif b==3:q=(1,z,X,0)
    elif b==11:
        # 4 Phi_11=(2x^5+x^4-2x^3+2x^2-x-2)^2+11(x^4+x)^2.
        U=2*X**5+X**4-2*X**3+2*X**2-X-2
        V=X**4+X
        q=tuple(a*pow(2,-1,B)%B for a in (U,3*V,V,V))
    else:raise AssertionError(b)
    assert (norm(q)*(1-X)-1+pow(X,b,B))%B==0
    return q


def words(s,L):
    T,e=generate(s,L)
    m=len(T)
    v=[1]+[T[x] for x in L]
    A,G,_=reduce_basis(m,v)
    def word(t):
        a=near(m,v,T[t],A,G)
        out=[a[0]*j+i for i,j in zip(a[1:],e)]
        assert prod(pow(b,u,s) for b,u in zip(L,out))%s==t
        return out
    return T,word


def ring(s,B,u,L,word,t,stat,added=None):
    def letter(b,X):
        if added and b==added[0]:
            _,a,c,subword=added
            Z=ring(s,B,X,L[:-1],subword,a,stat)
            W=ring(s,B,X,L[:-1],subword,c,stat)
            assert not any(Z[4:]+W[4:])
            r=pow(X,(s+1)//2*a,B)
            stat['octonion additions']+=1
            return Z[:4]+tuple(r*j%B for j in W[:4])
        return qword(b,X,B,s)+(0,)*4
    x=u
    z=(1,)+(0,)*7
    for b,e in zip(L,word(t)):
        for _ in range(abs(e)):
            if e<0:
                x=pow(x,pow(b,-1,s),B)
                z=omult(z,ocinv(letter(b,x),B),B)
                stat['inverse letters']+=1
            else:
                z=omult(z,letter(b,x),B)
                x=pow(x,b,B)
    assert x==pow(u,t,B) and (norm(z)*(1-u)-1+x)%B==0
    return z


def run():
    stat=Counter()
    dual_toy(stat)
    for s in range(3,2000,2):
        if not prime(s):continue
        for L in ([2],[2,3],[2,3,11]):
            if s<=max(L):continue
            T,e=generate(s,L)
            m=len(T)
            w=next(g for g in T if T[g]==1)
            pair=pair_count(s,T)
            stat['partial counts']+=m
            added=None
            if m%2:
                for r in [r for r in range(3,m+1,2) if m%r==0]:
                    h=telescope(s,w,m,r)
                    if h:
                        stat['even via interval']+=1
                        added=(1,h)
                if (s-1)//m==((s-1)&(1-s)):
                    j,c=half(s,m)
                    assert c in T and order((2+c)%s,s)%2==0
                    added=(2,c)
                    stat['even via radical']+=1
            if s>160 or not pair:continue
            p,r=[t for t in range(2*s+1,150*s+2,2*s) if prime(t)][:2]
            B=p*p*r
            u=root(B,s,[(p,p*p),(r,r)])
            T,word=words(s,L)
            a,c=pair
            A=ring(s,B,u,L,word,a,stat)
            C=ring(s,B,u,L,word,c,stat)
            assert (1+u*(norm(A)+pow(u,a,B)*norm(C)))%B==0
            stat['mixed witnesses']+=1
            if added:
                a,c=added
                j=(a+c)%s
                U,more=words(s,L+[j])
                Z=ring(s,B,u,L+[j],more,s-1,stat,(j,a,c,word))
                assert (1+u*norm(Z))%B==0
                stat['expanded witnesses']+=1
    print(dict(sorted(stat.items())))
    assert stat['dual combine'] and stat['expanded witnesses'] and stat['inverse letters']
    print("PASS")


if __name__=='__main__':
    assert __debug__
    run()

