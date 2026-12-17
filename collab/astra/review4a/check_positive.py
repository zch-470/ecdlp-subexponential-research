"""Independent checks of #013 Track 4A §§6–8. No Neon imports.
Python 3.10+, no packages. Toy finite tests only.
"""
from collections import Counter
from decimal import Decimal,getcontext
from fractions import Fraction
from math import gcd,isqrt,lcm
from itertools import product

stats=Counter()


def add(P,Q,A,p):
    if P is None: return Q
    if Q is None: return P
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        s=(3*x*x+A)*pow(2*y,-1,p)%p
    else:
        s=(v-y)*pow(u-x,-1,p)%p
    x3=(s*s-x-u)%p
    return x3,(s*(x-x3)-y)%p


def mul(P,n,A,p):
    R=None
    for _ in range(n): R=add(R,P,A,p)
    return R


def orbit_counterexample():
    p=61
    P=(1,35)
    orbit=[mul(P,i,0,p) for i in range(5)]
    assert pow(13,3,p)==1 and (P[1]**2-P[0]**3-4)%p==0
    assert mul(P,5,0,p) is None and (13,35) not in orbit
    assert all((i*i+i+1)%5 for i in range(5))
    print("Invariant-line counterexample",orbit,"omega(P)=(13,35)")


def kernel_values(p,ell,A,B,r,expected):
    # Independent of Tate series. For odd order ℓ=3,5 determine kernels
    # by enforcing doubling x(2T)=x(T) or x(2T)=s-x(T), respectively.
    A%=p
    B%=p
    pts=[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-A*x-B)%p==0]
    N=len(pts)+1
    assert N%r==0
    P=next(Q for T in pts if (Q:=mul(T,N//r,A,p)) and Q[0]
           and pow(4*Q[0]+1,(p-1)//2,p)==1)
    assert mul(P,r,A,p) is None
    kernels=[]
    if ell==3:
        for x in range(p):
            den=4*(x**3+A*x+B)%p
            if den and ((3*x*x+A)**2-3*x*den)%p==0:
                kernels.append((x,0))
    else:
        assert ell==5
        for s,t in product(range(p),repeat=2):
            if (s*s-4*t)%p==0: continue
            # ring k[x]/(x²-sx+t)
            def prod(X,Y):
                a,b=X
                c,d=Y
                return (a*c-b*d*t)%p,(a*d+b*c+b*d*s)%p
            D=((B-s*t)%p,(s*s-t+A)%p)   # x³+Ax+B
            if prod(D,((D[0]+s*D[1])%p,-D[1]))[0]==0: continue
            L=((A-3*t)%p,3*s%p)
            if prod(L,L)==prod(D,(4*s,4)):
                kernels.append((s,t))
    assert kernels
    s,t=min(kernels)
    x,y=P
    W=[0,1,2*y%p,(3*x**4+6*A*x*x+12*B*x-A*A)%p]
    values=[]
    for v in (1,2,3):
        X=mul(P,v,A,p)[0]
        z=X-s if ell==3 else X*X-s*X+t
        values.append(z*pow(W[v],ell-1,p)%p)
    assert values==expected,(p,P,kernels,values)
    print("Independent kernel values",p,ell,"P",P,"kernels",kernels,"values",values)


def eisenstein():
    # Direct, integral Tate series via h(Z)=Z/(1-Z)^2, no field reduction.
    K=512
    D=[0]*(K+1)
    for j in range(1,K+1):
        for k in range(1,K//j+1): D[k*j]+=k
    for ell in (3,5,7,11,13,17,29,43):
        direct=[0]*(K+1)
        for j in range(1,ell//2+1):
            for a in range(-K//ell-2,K//ell+3):
                m=abs(ell*a+j)
                for k in range(1,K//m+1): direct[k*m]+=k
            for i in range(1,K//ell+1): direct[ell*i]-=2*D[i]
        correct=[D[i]-(ell*D[i//ell] if i%ell==0 else 0) for i in range(K+1)]
        assert correct==direct
        wrong=Fraction(ell-1,24)-Fraction(1-ell,24)
        assert wrong==Fraction(ell-1,12)!=direct[0]
        stats["eisenstein_coeffs"]+=len(correct)


def power(f,j,p,K):
    z=[1]+[0]*K
    while j:
        if j&1: z=prodpoly(f,z,p,K)
        f=prodpoly(f,f,p,K)
        j//=2
    return z


def prodpoly(f,g,p,K):
    return [sum(f[j]*g[i-j] for j in range(i+1))%p for i in range(K+1)]


def residue():
    # Test G(S)=S^h.  The three-part splitting into branches is synthetic.
    # Build q^b decimation contamination at all other indices, which W(q^b) kills.
    for p,b,K in [(7,3,12),(13,5,16),(47,5,36),(113,3,24)]:
        S=[0,-1,3,7]+[0]*(K-2)
        S=[a%p for a in S]
        def inv(f):
            x=[pow(f[0],-1,p)]
            for i in range(1,K+1):
                x.append(-x[0]*sum(x[i-j]*f[j] for j in range(1,i+1))%p)
            return x
        ds=[(j+1)*S[j+1]%p for j in range(K+1)]
        W=prodpoly(prodpoly(ds,inv([1]+[-s for s in S[1:]]),p,K),
                   power(inv(S[1:]),K+1,p,K),p,K)
        for h in range(K+1):
            f=power(S,h,p,K)
            A=[(i**2+2*h+7)%p for i in range(K+1)]
            z=[(j**2+h+3)%p for j in range(b*K+1)]
            for i in range(K+1): z[b*i]=(f[i]-A[i])*pow(b,-1,p)%p
            WW=[W[j//b] if j%b==0 else 0 for j in range(b*K+1)]
            assert (sum(A[j]*W[K-j] for j in range(K+1))+
                    b*sum(z[j]*WW[b*K-j] for j in range(b*K+1)))%p==1
            stats["residue_monomials"]+=1


def check_costs():
    getcontext().prec=50
    Q=Decimal
    s2,s5,s6,s8,s14=[Q(i).sqrt() for i in (2,5,6,8,14)]
    g=s8-s6
    assert g<1/s6
    # Dense model, factored model and two geometric variants.
    def loc(a,g):
        k=max(1/a,g)
        return g+3*k+a/2
    for name,x,a,other in [
        ("dense optimum",g,s6,lambda x,a:x+6/a),
        ("literal",s2/4,2*s2,lambda x,a:4*(x+1/a)),
        ("strict claimed",(5*s2+s5)/30,3/(s8-6*(5*s2+s5)/30),
         lambda x,a:3*(2*x+1/a)),
        ("naive",(s14-s2)/12,1/(s8/6-(s14-s2)/12),lambda x,a:6*(x+1/a))]:
        assert abs(loc(a,x)-s8)<Q("1e-45")
        assert abs(other(x,a)-s8)<Q("1e-45")
        print(name, "gamma",round(x,9),"a",round(a,9))
    assert 2*(1+Q("0.25")).sqrt()>2


if __name__=="__main__":
    assert __debug__
    orbit_counterexample()
    kernel_values(113,3,-264*9,1694*27,31,[74,1,96])
    kernel_values(47,5,-608*25,5776*125,61,[9,32,42])
    eisenstein()
    residue()
    check_costs()
    print("PASS",dict(stats))
