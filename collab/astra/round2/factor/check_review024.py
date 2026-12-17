"""Independent small checks of #024, positive side. Python 3.10+ stdlib, no imports from Neon.
The scalar grid uses direct character orthogonality and independently regenerated reciprocal.
Only the final reference side uses dense polynomials.
"""
from decimal import Decimal, getcontext
from math import comb


def add(P,Q,A,p):
    if not P: return Q
    if not Q: return P
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        m=(3*x*x+A)*pow(2*y,-1,p)%p
    else:
        m=(v-y)*pow(u-x,-1,p)%p
    X=(m*m-x-u)%p
    return X,(m*(x-X)-y)%p


def scalar(P,h,A,p):
    R=None
    for _ in range(h): R=add(R,P,A,p)
    return R


def points(A,B,p):
    return [(x,y) for x in range(p) for y in range(p) if (y*y-x*x*x-A*x-B)%p==0]


def pairing():
    p=61
    P,B=(1,35),(13,35)
    assert pow(13,3,p)==1
    def f(R,Q):
        # div(line_T) = 2[T]+[-2T]-3[O]. Since 4R=-R, this gives div f=5[R]-5[O].
        def tangent(T):
            x,y=T
            return (Q[1]-y-3*x*x*pow(2*y,-1,p)*(Q[0]-x))%p
        D=add(R,R,0,p)
        return tangent(R)**2*tangent(D)*pow(Q[0]-D[0],-2,p)%p
    def weil(R,Q):
        return -f(R,Q)*pow(f(Q,R),-1,p)%p
    z=weil(P,B)
    assert z==20 and pow(z,5,p)==1
    distinct={add(scalar(P,h,0,p),scalar(B,k,0,p),0,p) for h in range(5) for k in range(5)}
    assert len(distinct)==25 and distinct.issubset(set(points(0,4,p)+[None]))
    assert all(scalar(T,5,0,p) is None for T in distinct)
    for h in range(1,5):
        for k in range(1,5):
            assert weil(scalar(P,h,0,p),scalar(B,k,0,p))==pow(z,h*k,p)
    p=73
    pts=points(0,1,p)
    assert len(pts)+1==84 and (p-1)%7!=0
    order7=[P for P in pts if scalar(P,7,0,p) is None]
    assert len(order7)==6
    roots=[j for j in range(2,p) if pow(j,3,p)==1]
    assert len(roots)==2
    for P in order7:
        for r in roots:
            B=(P[0]*r%p,P[1])
            lam=next(i for i in range(7) if scalar(P,i,0,p)==B)
            assert lam in (2,4)
            d,a,b=min((a*a-a*b+b*b,a,b) for a in range(-4,5) for b in range(-4,5)
                      if (a or b) and (a+lam*b)%7==0)
            assert d==7 and (a+b*r)%p!=0
    print("F61 pairings",16,"value",z,"F73 eigenline checks",len(order7)*len(roots))


def x03():
    A,B,p=-264,1694,257
    Pts=points(A,B,p)
    assert len(Pts)+1==276
    P=next(R for T in Pts if (R:=scalar(T,12,A,p)) and R[0] and
           pow(1+4*R[0],(p-1)//2,p)==1)
    assert scalar(P,23,A,p) is None
    roots=[x for x in range(p) if (3*x**4+6*A*x*x+12*B*x-A*A)%p==0]
    assert len(roots)==2
    z=(P[0]-roots[0])%p
    assert z==55,(P,roots,z)
    print("F257 X0(3) direct target",P,roots,z)


def geom(x,m,p):
    return m%p if x==1 else (pow(x,m,p)-1)*pow(x-1,-1,p)%p


def orbit(p,size):
    assert (p-1)%size==0 and (size&(size-1))==0
    g=pow(3,(p-1)//size,p)
    assert pow(g,size//2,p)==p-1
    a=1
    for _ in range(size):
        yield a
        a=a*g%p


def reciprocal(x,h,p):
    N=1<<(h*h).bit_length()
    out=0
    for z in orbit(p,N):
        j,t,L=0,0,0
        while t<=h:
            L=(L+(-1)**j*(2*j+1)*pow(z,t,p))%p
            j+=1
            t+=j
        out+=geom((1-L)%p,h+1,p)*geom(x*pow(z,-1,p)%p,h+1,p)
    return out*pow(N,-1,p)%p


def test_grid(p,l,K):
    # Synthetic scalar branch. G=1+3t, r=t, S=2t/(1-t), Q=(1+2t)/Lambda(q), t=q^l.
    # W=2^{-K}(1-t)^K/(1-3t) is evaluated as an ordinary polynomial representative.
    h=l*K
    def D(x,b):
        return sum(j*pow(x,i*j,p) for i in range(1,b+1) for j in range(1,b//i+1))%p
    N=1<<((2*l+4)*h).bit_length()
    out=0
    for x in orbit(p,N):
        t=pow(x,l,p)
        s=((1+3*t)*(D(x,h)-l*D(t,K))+((l-1)//2)*t)%p
        y=1
        for j in range(l):
            y=y*(s-j)%p
        W=pow(2,-K,p)*pow(1-t,K,p)*geom(3*t%p,K+1,p)%p
        Q=(1+2*t)*reciprocal(x,h,p)%p
        out+=y*Q*W*pow(x,-h,p)
    out=out*pow(N,-1,p)%p
    # Independent dense reference. Jacobi's derivative product via prod(1-q^j)^(-3).
    def conv(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(h+1)]
    I=[1]+[0]*h
    for j in range(1,h+1):
        for _ in range(3):
            for i in range(j,h+1):
                I[i]=(I[i]+I[i-j])%p
    Q=[(I[i]+(2*I[i-l] if i>=l else 0))%p for i in range(h+1)]
    D0=[sum(j for j in range(1,i+1) if i%j==0 and j%l!=0) for i in range(h+1)]
    s=[(D0[i]+(3*D0[i-l] if i>=l else 0)+((l-1)//2 if i==l else 0))%p for i in range(h+1)]
    W=[0]*(h+1)
    for j in range(K+1):
        W[j*l]=pow(2,-K,p)*sum((-1)**i*comb(K,i)*3**(j-i) for i in range(j+1))%p
    prod=conv(Q,W)
    for j in range(l):
        prod=conv(prod,[(s[0]-j)%p]+s[1:])
    assert out==prod[h],(p,l,K,out,prod[h])
    print("Synthetic scalar grid",p,l,K,N,"inner",1<<(h*h).bit_length(),"coefficient",out)


def ledger():
    getcontext().prec=75
    s6,s8=Decimal(6).sqrt(),Decimal(8).sqrt()
    k=1/s6
    for strict in (False,True):
        g=(s8-s6)/(2 if strict else 1)
        grid=k+(2 if strict else 1)*g
        costs=[grid+5*k,grid+2*k+s6/2,2*grid,7*g,grid+Decimal("2.5")*(k+g)]
        if not strict: costs.extend([3*g+2*k,3*(g+k)])
        assert abs(max(costs)-s8)<Decimal("1e-70")
        print("single-grid" if strict else "stored",round(g,12),round(max(costs),12))
    assert (s8-s6)/694>Decimal("0.000546")


if __name__=="__main__":
    assert __debug__
    pairing()
    x03()
    for conf in [(257,3,5),(65537,5,4),(65537,7,4)]:
        test_grid(*conf)
    ledger()
    print("PASS")
