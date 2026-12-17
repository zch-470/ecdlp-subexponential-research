"""Exact finite Tate checks of the large-index trace in Sections 3 and 7.

Standard library only. Arithmetic is in F_p((T)), T^M=t. No real inputs.
All units in the tests have form c(1+t)^v, with v any signed integer.
The direct side takes the M^2 division arguments, divides ordinary theta
series, and uses no cone formula. The other side enumerates the thin chart,
including possible negative t orders, and pairs r=0 exactly.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt
from random import Random


def sg(n): return -1 if n&1 else 1
def tri(n): return n*(n-1)//2
def ceildiv(x,y):return -((-x)//y)


class Ops:
    def __init__(self,p,M,K):
        self.p,self.M,self.K=p,M,K
        assert p%M==1 and M%2 and p>3
        self.roots=[i for i in range(1,p) if pow(i,M,p)==1]
        assert len(self.roots)==M

    def conv(self,a,b):
        assert len(a)==len(b)
        n=len(a);out=[0]*n
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b[:n-i]):
                    if y:out[i+j]+=x*y
        return [z%self.p for z in out]

    def div(self,a,b):
        assert len(a)==len(b)
        p=self.p; inv=pow(b[0],-1,p);v=[]
        for i,c in enumerate(a):
            v.append((c-sum(b[i-j]*x for j,x in enumerate(v)))*inv%p)
        return v

    @lru_cache(None)
    def choose(self,m,n):
        v=[1];x=1
        for j in range(1,n+1):
            x=x*(m-j+1)//j
            v.append(x%self.p)
        return tuple(v)

    def unit(self,a,b,N,step=1):
        out=[0]*(N+1)
        out[::step]=[a*v%self.p for v in self.choose(b,N//step)]
        return out

    def add(self,out,j,c,e,step=1):
        if not c or j>=len(out):return
        assert j>=0
        for i,v in enumerate(self.choose(e,(len(out)-1-j)//step)):
            out[j+step*i]+=c*v

    def theta(self,c,r,v,N,base=0,deriv=False,step=1):
        # T^{-base} Θ(c T^r(1+T^step)^v, T^step), exact through T^N.
        m=step
        lo,hi=0,0
        center=(-r)//m
        def term(l):return m*tri(l)+r*l
        while term(center-lo)<=N+base: lo+=1
        while term(center+hi+1)<=N+base:hi+=1
        # center is either minimizer or one below; include both neighbours.
        out=[0]*(N+1)
        for l in range(center-lo,center+hi+2):
            j=term(l)-base
            if j>N:continue
            assert j>=0
            self.add(out,j,sg(l)*pow(c,l,self.p)*(l if deriv else 1),l*v,step)
        return [x%self.p for x in out]

    def J(self,c,v,N,step=1):
        out=[0]*(N+1)
        for l in range(isqrt(2*N//step)+2):
            j=step*tri(l+1)
            if j>N:break
            for k in range(-l,l+1):
                self.add(out,j,sg(l)*pow(c,k,self.p),k*v,step)
        return [x%self.p for x in out]

    def theta_low(self,r):
        k=(-r)//self.M
        return min(self.M*tri(i)+r*i for i in (k,k+1,k+2))

    def direct(self,delta,A,R,z0,vu,deriv_at_one=False):
        """Integral F-sharp = ∏A_i^(1/2) F in the notation of the note.
        Z=(z0*(1+t)^vu)^M. If requested, compute dF-sharp/dZ at Z=1.
        """
        M,p,N=self.M,self.p,self.K*self.M
        if deriv_at_one: assert vu==0 and z0==1
        e=(1-M-sum(delta))//2
        invM=pow(M,-1,p)
        out=defaultdict(int)
        for b in range(M):
            for root in self.roots:
                y=root*z0%p
                if not b and y==1 and not vu:
                    # θ(Y^M)/θ(Y) at Y=1; J'(1)=0.
                    f=self.unit(1,0,N,M)
                    df=self.unit(0,0,N,M)
                    for d,(c,u) in zip(delta,A):
                        fac=self.theta(c,0,u,N,step=M)
                        g=self.theta(c,0,u,N,deriv=True,step=M)
                        df=[(x+d*w)%p for x,w in zip(self.conv(df,fac),self.conv(f,g))]
                        f=self.conv(f,fac)
                    if deriv_at_one:
                        f=[(x-(sum(delta)//2)*w)*invM%p for x,w in zip(df,f)]
                    for j,v in enumerate(f):out[j]+=v
                    continue
                if not deriv_at_one and not vu and pow(z0,M,p)==1:
                    continue
                # Exact lower bounds.  Cancellations in numerator factors are allowed.
                numer_low=self.theta_low(M*b)
                denom_low=M if b==0 and y==1 else 0
                if denom_low:assert vu%p
                periods=[self.theta_low(d*b) for d in delta]
                shift=M*b*b+e*b+numer_low+sum(periods)-denom_low
                K=N-shift
                if K<0:continue
                z=pow(z0,M,p); zv=M*vu
                f=self.unit(invM*pow(z,2*b,p)*pow(R[0],b,p)*pow(y,e,p),
                            2*b*zv+R[1]*b+e*vu,K,M)
                num=self.theta(z,M*b,zv,K,numer_low,deriv_at_one,M)
                f=self.conv(f,num)
                if denom_low:
                    g=self.theta(y,b,vu,K+denom_low,0,False,M)[denom_low:]
                else:
                    g=self.theta(y,b,vu,K,0,False,M)
                f=self.div(f,g)
                for d,(c,u),low in zip(delta,A,periods):
                    g=self.theta(c*pow(y,d,p)%p,b*d,u+d*vu,K,low,False,M)
                    f=self.conv(f,g)
                for j,v in enumerate(f):out[j+shift]+=v
        assert all(not(v%p) for j,v in out.items() if j%M)
        return {j//M:v%p for j,v in out.items() if not j%M and v%p}

    def short(self,delta,A,R,z0,vu,terms,deriv_at_one=False):
        M,p=self.M,self.p
        z=pow(z0,M,p);zv=M*vu
        lo=-((len(delta)+7)//8+2)
        N=self.K-lo
        zero,rest=[0]*(N+1),[0]*(N+1)
        for r,xi,m,E,sign in terms:
            c=sign*pow(z,m,p)*pow(R[0],r,p)%p
            v=m*zv+r*R[1]
            for i,(a,g) in zip(xi,A):
                c=c*pow(a,i,p)%p
                v+=g*i
            if deriv_at_one:c*=m if r==0 else -1
            self.add(zero if not r else rest,E-lo,c,v)
        if deriv_at_one:
            # At Z=1, J(1)=Λ, J'(1)=0, Θ'(1)=-Λ.
            assert z==1 and zv==0
            vals=[(u+v)%p for u,v in zip(zero,rest)]
        else:
            J=self.J(z,zv,N)
            Lam=self.J(1,0,N)
            theta=self.theta(z,0,zv,N)
            vals=self.div([(u+v)%p for u,v in zip(self.conv(J,zero),self.conv(theta,rest))],Lam)
        return {j+lo:v for j,v in enumerate(vals) if v}


def support(delta,M,K,chart=None):
    """Enumerate via n-prime norm directly, then check every label against
    the original torsion-sum expansion and the proposed short coordinates.
    """
    h=len(delta)
    assert sum(i*i for i in delta)==M*M+1
    assert sum(delta)%2==0
    rows=[]
    xi=[0]*h
    def emit(r,energy,dz,norm):
        nu,b=divmod(r,M)
        assert dz%2==0
        lower=r+(dz//2+nu+(M-1)//2)//M
        base=energy+r*(1-r)//2
        if not r:
            if base>K:return
            mr=[lower]
        elif r>0:mr=range(lower,(K-base)//r+1)
        else:mr=range(lower-1,ceildiv(K-base,r)-1,-1)
        for m in mr:
            E=base+r*m
            assert E<=K
            w2=2*m+1
            C2=M*(w2-2*r)-dz
            v2=C2-2*nu
            chi=(int(r>=0)-int(2*r>=M*(C2+1)))
            assert chi==int(nu>=0)-int(v2<0)==(1 if r>=0 else -1)
            if not r: assert 1<=v2<2*M+1
            ls=[l+nu*d for l,d in zip(xi,delta)]
            assert sum(d*(2*l-1) for d,l in zip(delta,ls))+v2==M*(w2-2*b)
            assert 2*E==2*sum(tri(l) for l in ls)+nu**2+nu*v2+b*b+b*(w2-2*b)
            assert sg(sum(ls)+nu+b)==sg(sum(xi)+r)
            # norm = 4 M² ||n'||², v2' = 2M v'.
            vp=M*v2-2*b
            assert (8*E+h)*M*M==norm+4*r*r+4*r*vp
            assert (8*E+h)*M*M>=norm+2*r*r-8*M*M+4*r*M*v2
            if chart: check_chart(M,delta,xi,r,chart)
            rows.append((r,tuple(xi),m,E,chi*sg(sum(xi)+r)))
    def rec(i,r,left,energy,dz,used):
        if i==h:
            emit(r,energy,dz,used)
            return
        a=M-2*delta[i]*r;H=isqrt(left)
        for u in range(ceildiv(a-H,2*M),(a+H)//(2*M)+1):
            cost=(2*M*u-a)**2
            xi[i]=u
            rec(i+1,r,left-cost,energy+tri(u),dz+delta[i]*(2*u-1),used+cost)
    H=isqrt((8*K+h+1)*M*M)
    for r in range(ceildiv(M-H,2),(M+H)//2+1):
        bound=(8*K+h)*M*M-4*r*r+4*r*M
        if bound>=0:rec(0,r,bound,0,0,0)
    return rows


def check_chart(M,delta,xi,r,chart):
    B,aa,crows=chart
    s=len(aa);z=[2*l-1 for l in xi]
    y=[aa[i]*z[s-1]+(B*z[i] if i<s-1 else 0)-(z[i-1] if i else 0)
       +(2*r if not i else 0) for i in range(s)]
    tail=[z[s+j]-sum(c*u for c,u in zip(row,z)) for j,row in enumerate(crows)]
    np=[M*x+2*r*d for x,d in zip(z,delta)]
    for i in range(s):
        assert M*y[i]==aa[i]*np[s-1]+(B*np[i] if i<s-1 else 0)-(np[i-1] if i else 0)
    for j,row in enumerate(crows):
        assert M*tail[j]==np[s+j]-sum(c*u for c,u in zip(row,np))
    # Reconstruct z,r using only chart, and verify (A^t)^-1 formula.
    v=[0]*len(z);v[s-1]=z[s-1]
    for i in range(s-1,0,-1):
        v[i-1]=aa[i]*v[s-1]+(B*v[i] if i<s-1 else 0)-y[i]
    assert y[0]-B*v[0]-aa[0]*v[s-1]==2*r
    for j,row in enumerate(crows):v[s+j]=tail[j]+sum(c*u for c,u in zip(row,v))
    assert v==z
    assert np[s-1]==sum(B**j*y[j] for j in range(s))
    for i in range(s-1):
        assert np[i]==delta[i]*np[s-1]-M*sum(B**(j-i-1)*y[j] for j in range(i+1,s))


def choose_units(p,M,delta,seed):
    rng=Random(seed)
    assert delta[0]==1
    A=[(rng.randrange(1,p),rng.randrange(-2,3)) for _ in delta]
    R=(rng.randrange(1,p),rng.randrange(-2,3))
    c=pow(R[0],M,p);v=M*R[1]
    for d,(x,w) in zip(delta[1:],A[1:]):
        c=c*pow(x,-d,p)%p;v-=d*w
    A[0]=(c,v)
    return A,R


def run():
    tests=[
        (3,7,(1,3),10,None),
        (3,13,(1,-3,0),7,None),
        (3,13,(1,)*10,0,(3,[0,1],[[0,1]]*8)),
        (5,11,(1,1,2,1,1,3,3),1,(3,[2,1],[[0,k] for k in [2,1,1,3,3]])),
        (5,31,(1,0,-5),6,None),
        (7,29,(1,1,3,3,2,1,5),1,(5,[2,1],[[0,k] for k in [3,3,2,1,5]])),
        (9,19,(1,9),7,None),
        (11,23,(1,-11),7,None),
        (13,53,(1,5,12),4,None),
        (15,31,(5,1,1,9,9,6,1),1,(3,[0,2,1],[[1,4,0],[1,4,0],[1,1,0],[0,1,0]])),
    ]
    count=records=checked=0
    for M,p,delta,K,chart in tests:
        ring=Ops(p,M,K)
        rows=support(delta,M,K,chart)
        records+=len(rows)
        if chart:checked+=len(rows)
        order=min(r[3] for r in rows)
        print('M',M,'p',p,'h',len(delta),'K',K,'paired terms',len(rows),'minimum',order,flush=True)
        for seed in range(2):
            if delta[0]==1:A,R=choose_units(p,M,delta,seed)
            else:
                aa=list(delta);aa[0],aa[1]=aa[1],aa[0]
                A,R=choose_units(p,M,aa,seed);A[0],A[1]=A[1],A[0]
            # Includes Z=1, varying Z with unit initial value, and a
            # nonsingular initial value with varying unit coefficients.
            for z0,u,deriv in [(1,0,False),(1,0,True),(1,1,False),(2,-1,False),(3,0,False)]:
                direct=ring.direct(delta,A,R,z0,u,deriv)
                short=ring.short(delta,A,R,z0,u,rows,deriv)
                assert direct==short,(M,p,delta,A,R,z0,u,deriv,direct,short)
                count+=1
            if len(delta)==10:
                Z=pow(2,M,p)
                direct=ring.direct(delta,A,R,2,0)
                coef=(1-Z)*(R[0]**2-R[0]*pow(Z,-1,p))%p
                assert direct.get(-1,0)==coef
    print('exact series checks',count,'support terms',records,'ragged chart checks',checked)


if __name__=='__main__':run()
