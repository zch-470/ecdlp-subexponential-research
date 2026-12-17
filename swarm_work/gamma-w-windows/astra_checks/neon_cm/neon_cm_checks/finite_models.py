"""Toy finite-algebra checks for the review. Uses only the Python standard library.

The net below is the confluent determinant for a short Weierstrass equation.
It deliberately has no elliptic discrete-log search routine.
"""
from functools import lru_cache
from itertools import product
from math import comb


class ToyCurve:
    def __init__(self, p, A, B):
        self.p, self.A, self.B = p, A, B
        self.points = [(x,y) for x in range(p) for y in range(p)
                       if not (y*y - x**3 - A*x - B) % p]

    def neg(self, P):
        return None if P is None else (P[0],(-P[1])%self.p)

    def add(self, P, Q):
        p=self.p
        if not P or not Q: return P or Q
        x,y=P; u,v=Q
        if x==u and (y+v)%p==0:return None
        s=((3*x*x+self.A)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
        z=(s*s-x-u)%p
        return z,(s*(x-z)-y)%p

    @lru_cache(None)
    def W(self, points, w):
        p=self.p
        inp=[(P,abs(n),1 if n>0 else -1) for P,n in zip(points,w) if n]
        n=sum(k for P,k,sg in inp)
        if not n: return 0
        assert len({P[0] for P,_,_ in inp})==len(inp)
        f=1
        M=[]
        for j,((x,y),k,sg) in enumerate(inp):
            h=k*(k-1)//2
            f*=pow(-1,h)*pow(sg,k*n+sum(k*r for _,r,_ in inp[j+1:]))*pow(-2*sg*y,h,p)
            for (u,v),r,eps in inp[j+1:]:
                if eps==sg:f*=pow(u-x,-k*r,p)
            f%=p
            yy=[sg*y%p]
            deriv={1:3*x*x+self.A,2:3*x,3:1}
            for r in range(1,k):
                num=deriv.get(r,0)-sum(yy[l]*yy[r-l] for l in range(1,r))
                yy.append(num*pow(2*sg*y,-1,p)%p)
            for l in range(k):
                row=[int(l==0)]
                for deg in range(2,n+1):
                    t=(deg-3)//2 if deg%2 else deg//2
                    val=sum(comb(t,z)*pow(x,t-z,p)*(yy[l-z] if deg%2 else int(l==z))
                            for z in range(min(t,l)+1))
                    row.append(val%p)
                M.append(row)
        for i in range(n):
            j=next((j for j in range(i,n) if M[j][i]),None)
            if j is None:return 0
            if j!=i: f=-f;M[i],M[j]=M[j],M[i]
            d=M[i][i]; f=f*d%p
            inv=pow(d,-1,p)
            for j in range(i+1,n):
                m=M[j][i]*inv%p
                if m:
                    for l in range(i,n):
                        M[j][l]=(M[j][l]-m*M[i][l])%p
        return f%p


def kernel_ratio(E, psi, a, degree):
    p=E.p
    kern=tuple(P for P in E.points if psi(P) is None)
    assert len(kern)==degree-1
    def usable(seq):
        return all(P and P[1] for P in seq) and len(set(P[0] for P in seq))==len(seq)
    choices=(P for P in product(E.points,repeat=2) if usable(P) and usable(tuple(map(psi,P))))
    counts=[0,0,0]
    for ic,Ps in enumerate(choices):
        if ic==4: break
        Rs=tuple(map(psi,Ps))
        def F(w):
            d=E.W(Ps,w)
            for T in kern: d=d*E.W(Ps+(T,),w+(1,))%p
            return E.W(Rs,w)*pow(d,-1,p)%p
        f20,f02,f11=F((2,0)),F((0,2)),F((1,1))
        assert f20*f02*f11%p
        def t2(k):return k*(k-1)//2
        for i,j in product(range(-4,5),repeat=2):
            w=i,j
            f=pow(a,t2(i+j-1),p)*pow(f20,t2(i),p)*pow(f02,t2(j),p)*pow(f11,i*j,p)%p
            for T in kern:f=f*E.W(Ps+(T,),w+(1,))%p
            ww=E.W(Ps,w)
            assert E.W(Rs,w)==f*ww%p
            if not ww: assert f
            if w==(0,0):assert f==a%p
            counts[0]+=1
            counts[1]+=int(not ww)
            counts[2]+=int(not f)
    print('kernel degree',degree,'identity/hits/kernel exceptions',counts)
    assert min(counts)>0


def sign_counterexamples():
    p=151
    E=ToyCurve(p,0,12)
    assert 1+len(E.points)==175
    P,Q=(5,52),(37,69)
    z=118
    def omega(R): return (z*R[0]%p,R[1])
    assert omega(P)==(137,52) and omega(Q)==(138,69)
    assert E.add(E.add(P,P),P)==E.neg(E.add(P,P))
    assert E.add(E.add(Q,Q),E.add(Q,Q))==omega(Q)==E.neg(E.add(E.add(Q,Q),Q))
    pts=(P,omega(P),Q,omega(Q))
    def W(c,a,b):return E.W(pts,(c,0,-a,-b))
    def gate(A):
        total=0
        for j in range(len(A)-1):
            a,b=A[j]; u,v=A[j+1]
            term=W(0,u-a,v-b)*W(2,u+a,v+b)
            for h,(r,s) in enumerate(A):
                if h!=j and h!=j+1:term*=W(1,r,s)**2
            total=(total+term)%p
        return total*pow(W(0,1,0),-1,p)%p
    wrong=gate([(0,0),(-9,0),(-10,0),(-10,5)])
    right=gate([(0,0),(-15,0),(-15,-5)])
    assert wrong and not right
    print('prime-field sign test: wrong/right gate',wrong,right)
    E=ToyCurve(13,7,0)
    assert len(E.points)+1==18 and (-4)**3-3*13*(-4)==92
    P=(3,3)
    assert E.add(P,P)==E.neg(P)
    assert (45+9*8)%13==0 and (45-9*8)%13==12
    print('extension sign test: wrong/right gate at zero vector',0,(45-9*8)*6%13)


if __name__=='__main__':
    sign_counterexamples()
    E=ToyCurve(29,1,0)
    kernel_ratio(E,lambda P:E.add(P,((-P[0])%29,12*P[1]%29)),13,2)
    kernel_ratio(E,lambda P:E.add(P,P),2,4)
    E=ToyCurve(67,0,1)
    kernel_ratio(E,lambda P:E.add(P,E.neg((37*P[0]%67,P[1]))),1-37,3)
