"""Check #016 repaired E^2 on exact split small-prime torsion grids."""
from math import gcd,isqrt
from functools import cache
from itertools import product
from collections import Counter
import check_surface as S

def test(p,T,s,r,M,x,c,a,f):
    S.T=T
    stats=Counter()
    assert p==a*a+a*f*T+f*f
    N=p+1-2*a-T*f
    assert M%r==N%M==0 and gcd(M,p*f*s*6)==1
    A,B=(c,0) if T==0 else (0,c)
    u=-a*pow(f,-1,p)%p
    lam=(1-a)*pow(f,-1,M)%M
    assert (lam*lam-T*lam+1)%M==0
    def alpha(P):
        return None if P is None else (P[0]*pow(u,-2,p)%p,P[1]*pow(u,-3,p)%p)
    def neg(P):
        return (P[0],-P[1]%p) if P else None
    @cache
    def add(P,Q):
        if not P: return Q
        if not Q: return P
        X,Y=P
        Z,W=Q
        if X==Z:
            if (Y+W)%p==0: return None
            l=(3*X*X+A)*pow(2*Y,-1,p)%p
        else:
            l=(W-Y)*pow(Z-X,-1,p)%p
        h=(l*l-X-Z)%p
        return h,(l*(X-h)-Y)%p
    @cache
    def times(n,P):
        if n<0: return times(-n,neg(P))
        if not n:return None
        h=times(n//2,P)
        return add(add(h,h),P if n%2 else None)
    points=[None]
    ys=[[] for _ in range(p)]
    for y in range(p): ys[y*y%p].append(y)
    for j in range(p):
        points.extend((j,y) for y in ys[(j**3+A*j+B)%p])
    assert len(points)==N
    P=next(z for z in points[1:] if times(r,z) is None and all(times(i,z) for i in range(1,r)))
    Q=times(x,P)
    assert alpha(P)==times(lam,P)
    W=next(z for z in points[1:] if times(s,z) is None)
    Z=list(product(range(s),repeat=2))
    def act(w,P):
        return add(times(w[0],P),times(w[1],alpha(P)))
    marks=[act(z,W) for z in Z]
    assert len(set(marks))==s*s
    @cache
    def net(H,j):
        X,Y=H
        if j<0:return -net(H,-j)%p
        if j==0:return 0
        if j==1:return 1
        if j==2:return 2*Y%p
        if j==3:return (3*X**4+6*A*X**2+12*B*X-A*A)%p
        if j==4:return 4*Y*(X**6+5*A*X**4+20*B*X**3-5*A*A*X**2-4*A*B*X-8*B**2-A**3)%p
        k=j//2
        if j%2:
            return (net(H,k+2)*net(H,k)**3-net(H,k-1)*net(H,k+1)**3)%p
        return net(H,k)*pow(net(H,2),-1,p)*(net(H,k+2)*net(H,k-1)**2-net(H,k-2)*net(H,k+1)**2)%p
    @cache
    def mixed(H,J,j):
        if j<2:return 1
        return (H[0]-add(times(j-1,H),J)[0])*mixed(H,J,j-1)**2*pow(mixed(H,J,j-2),-1,p)%p
    def combine(a,b,m,n):
        assert gcd(m,n)==1
        h=pow(m,-1,n)
        v=pow(a,h,p)*pow(b,(1-m*h)//n,p)%p
        assert pow(v,m,p)==a and pow(v,n,p)==b
        return v
    def sample(H):
        Gamma=combine(pow(net(H,1+M),-1,p),net(H,2)*pow(net(H,2+M),-1,p)%p,M+2,M+4)
        gamma=combine(u*pow(net(H,lam),-1,p)%p,Gamma,lam**2-1,M)
        table=[]
        for J in marks:
            if J is None:
                row=[net(H,j)*pow(gamma,j*j,p)%p for j in range(M+r)]
            else:
                beta=combine(pow(pow(Gamma,M,p)*mixed(H,J,M),-1,p),
                             net(J,s+1)*pow(mixed(J,H,s+1),-1,p)%p,M,s)
                row=[mixed(H,J,j)*pow(gamma,j*j,p)*pow(beta,j,p)%p for j in range(M+r)]
            assert row[:M]==row[r:]
            table.append(row[:M])
            stats['joint']+=M
        return table
    L,R=sample(P),sample(Q)
    rows=S.rays(r,lam%r,x)
    # Use all s^4 grid points, with no input x in the actual two-factor sum.
    for i,j in product(range(s*s),repeat=2):
        value=sum(v*w for v,w in zip(L[i],R[j]))%p
        expect=any(add(act(y,marks[i]),act(z,marks[j])) is None for y,z in rows)
        assert (value==0)==expect,(p,T,s,r,M,x,P,Q,i,j,value,expect,rows)
        stats['zeros']+=expect
        stats['grid']+=1
    assert stats['zeros']==2*s*s-1
    print("p,T,s,r,M,x =",p,T,s,r,M,x,dict(stats))
    return stats

def main():
    assert __debug__
    total=Counter()
    for p,T,s,r,M,c,a,f in [(73,0,3,5,5,5,-8,3),(151,-1,5,7,7,12,-9,5),
             (409,0,3,5,25,11,-20,3),(409,0,3,25,25,11,-20,3),
             (1171,-1,5,7,49,3,-14,25),(1171,-1,5,49,49,3,-14,25),
             (449,0,7,5,5,3,-20,7),(991,-1,5,13,13,4,26,35)]:
        for x in sorted({1,2,r-1,isqrt(r)}):
            total.update(test(p,T,s,r,M,x,c,a,f))
    print("PASS",dict(total))
if __name__=='__main__': main()
