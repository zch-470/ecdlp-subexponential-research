"""Fixed tiny Tate-curve identities for the slope-one/slope-zero shear.
Run with python3 -B.  No logarithm search, and no command-line inputs.
Reuses only the previous support enumeration and integer helpers.  The
division traces use independent exact finite-field series arithmetic, in
particular in characteristic two at a zero of the displacement.
"""
from collections import defaultdict
from functools import lru_cache
from math import isqrt

from check_huge_trace import support, tri, sg


class Field:
    """Prime field, or binary field modulo Phi_{3^a} or Phi_{5^a}."""
    def __init__(self,p,order):
        self.p=p
        if p==2:
            a=3 if order%3==0 else 5
            k=order//a
            self.mod=sum(1<<(j*k) for j in range(a))
            d=self.mod.bit_length()-1
            self.q=1<<d
            assert (self.q-1)%order==0
            assert all((2**j-1)%order!=0 for j in range(1,d))
            # degree phi(order)=ord_order(2), so Phi is irreducible.
            self.g=2
        else:
            assert all(p%i for i in range(2,isqrt(p)+1))
            self.q=p
            self.g=next(i for i in range(2,p)
                        if pow(i,order,p)==1 and
                        all(pow(i,j,p)!=1 for j in range(1,order)))
        assert all(self.power(self.g,i)!=1 for i in range(1,order))
        assert self.power(self.g,order)==1

    def c(self,n):return n%self.p
    def add(self,x,y):return x^y if self.p==2 else (x+y)%self.p

    @lru_cache(200000)
    def mul(self,x,y):
        if self.p!=2:return x*y%self.p
        z=0
        while y:
            if y&1:z^=x
            x<<=1
            if x>=self.q:x^=self.mod
            y>>=1
        return z

    @lru_cache(100000)
    def power(self,x,n):
        assert x or n>=0
        if not x:return int(not n)
        if self.p!=2:return pow(x,n,self.p)
        n%=self.q-1
        v=1
        while n:
            if n&1:v=self.mul(v,x)
            x=self.mul(x,x)
            n>>=1
        return v

    def product(self,*xs):
        c=1
        for x in xs:c=self.mul(c,x)
        return c

    @lru_cache(None)
    def binom(self,n,k):
        x=1
        for j in range(1,k+1):x=x*(n+1-j)//j
        return self.c(x)

    def plus(self,a,b,sign=1):
        assert len(a)==len(b)
        return [self.add(x,self.mul(self.c(sign),y)) for x,y in zip(a,b)]

    def scale(self,a,c):
        return [self.mul(x,c) for x in a]

    def conv(self,a,*bs):
        for b in bs:
            assert len(a)==len(b)
            n=len(a)
            out=[0]*n
            for i,x in enumerate(a):
                if x:
                    for j,y in enumerate(b[:n-i]):
                        if y:out[i+j]=self.add(out[i+j],self.mul(x,y))
            a=out
        return a

    def div(self,a,b):
        assert len(a)==len(b) and b[0]
        r=list(a)
        v=self.power(b[0],-1)
        for i in range(len(a)):
            r[i]=self.mul(r[i],v)
            c=self.mul(r[i],self.c(-1))
            if not c:continue
            for j in range(1,len(b)-i):
                if b[j]:r[i+j]=self.add(r[i+j],self.mul(c,b[j]))
        return r

    def monomial(self,c,w,n,step=1):
        out=[0]*(n+1)
        self.acc(out,0,c,w,step)
        return out

    def acc(self,out,j,c,w,step=1):
        assert j>=0
        if j>=len(out) or not c:return
        out[j]=self.add(out[j],c)
        if not w:return
        for a in range(1,(len(out)-1-j)//step+1):
            u=j+a*step
            out[u]=self.add(out[u],self.mul(c,self.binom(w,a)))

    def theta(self,x,n,deriv=False,v=0,step=1,r=0,low=0):
        # theta of x T^r (1+T^step)^v, nome T^step, remove T^low.
        # deriv means U d/dU, not differentiation of the nome.
        out=[0]*(n+1)
        k=(-r)//step
        for l0,inc in [(k,-1),(k+1,1)]:
            l=l0
            while True:
                j=step*tri(l)+r*l-low
                if j>n:break
                assert j>=0
                c=self.mul(self.c(sg(l)*(l if deriv else 1)),self.power(x,l))
                self.acc(out,j,c,l*v,step)
                l+=inc
        return out

    def lam(self,n):
        # Jacobi's product identity. Independent of the division quotient.
        out=self.monomial(1,0,n)
        for j in range(1,n+1):
            for _ in range(3):
                for i in range(n,j-1,-1):
                    out[i]=self.add(out[i],self.mul(self.c(-1),out[i-j]))
        assert self.scale(self.theta(1,n,True),self.c(-1))==out
        return out


class Test:
    def __init__(self,p,M,r,delta,tvec,K):
        self.f=f=Field(p,M*r)
        self.M,self.r,self.d,self.K=M,r,delta,K
        self.lo=-((len(delta)+1)//8+1)
        self.B=f.power(f.g,M)
        self.sqrtB=f.power(self.B,(r+1)//2)
        assert f.power(self.sqrtB,2)==self.B
        self.roots=[f.power(f.g,r*j) for j in range(M)]
        self.A=tuple(f.power(self.B,j) for j in tvec)
        assert sum(x*y for x,y in zip(tvec,delta))==0
        assert all(x!=1 for x in self.A)
        assert len(tvec)==len(delta)
        self.rows=support(delta,M,K)
        self.euler=f.lam(K-self.lo)
        self.tails=0
        self.calls=0
        self.local=0
        self.orbits=0
        self.nonzero=0
        self.order=0
        self.horizon=0

    def m(self,A,n):
        return self.f.conv(*(self.f.theta(c,n) for c in A))

    @lru_cache(None)
    def direct(self,A,R,g0,u,deriv):
        # Direct trace over Y^M=t^b Z in F((T)), T^M=t,
        # Z=g0^M(1+t)^{uM}.  The derivative is only at Z=1.
        f,M,d=self.f,self.M,self.d
        P,V=f.power,f.product
        z=P(g0,M)
        near=int(z==1 and u!=0)
        N=(self.K+near)*M
        lo=self.lo*M
        assert not deriv or z==1 and not u
        assert V(*(P(x,v) for x,v in zip(A,d)))==P(R,M)
        out=[0]*(N-lo+1)
        e=(1-M-sum(d))//2
        inv=P(f.c(M),-1)
        def low(a):
            k=(-a)//M
            return min(M*tri(j)+a*j for j in (k,k+1))
        def add(offset,series):
            assert offset>=lo
            for j,c in enumerate(series):
                if offset+j<=N:out[offset+j-lo]=f.add(out[offset+j-lo],c)
        for b in range(M):
            for omega in self.roots:
                self.calls+=1
                y=f.mul(g0,omega)
                if b==0 and y==1 and not u:
                    # theta(Y^M)/theta(Y) = M + M(M-1)/2 (Y-1)+...
                    # Integer sum(d)/2 is formed BEFORE any reduction.
                    m=self.m(A,N//M)
                    if deriv:
                        derv=f.scale(m,f.c(-sum(d)//2))
                        for j,s in enumerate(d):
                            piece=f.conv(*(f.theta(x,N//M,i==j) for i,x in enumerate(A)))
                            derv=f.plus(derv,piece,s)
                        m=f.scale(derv,inv)
                    for j,c in enumerate(m):add(j*M,[c])
                    continue
                if z==1 and not u and not deriv:continue
                # For a different preimage at Z=1 only the derivative of
                # theta(Y^M) can contribute, since theta(Y) is nonzero.
                lnum=low(M*b)
                lden=M if b==0 and y==1 else 0
                lf=[low(a*b) for a in d]
                shift=M*b*b+e*b+lnum-lden+sum(lf)
                if shift>N:continue
                n=N-shift
                a=f.monomial(V(inv,P(z,2*b),P(R,b),P(y,e)),
                             (2*b*M+e)*u,n,M)
                a=f.conv(a,f.theta(z,n,deriv,u*M,M,M*b,lnum))
                de=f.theta(y,n+lden,False,u,M,b,0)[lden:]
                a=f.div(a,de)
                for c,h,l in zip(A,d,lf):
                    a=f.conv(a,f.theta(V(c,P(y,h)),n,False,u*h,M,b*h,l))
                add(shift,a)
        assert all(c==0 for j,c in enumerate(out) if j%M)
        return out[::M]

    @lru_cache(None)
    def angular(self,A,R,g0,u):
        # Compute the nonzero trace mode B, plus the endpoint polynomial D.
        f,M,K,lo=self.f,self.M,self.K,self.lo
        z=f.power(g0,M)
        mode=[0]*(K-lo+1)
        tails=defaultdict(lambda:[0]*(K+1))
        for r,xi,m,deg,sgn in self.rows:
            c=f.product(f.c(sgn),f.power(R,r),
                        *(f.power(x,n) for x,n in zip(A,xi)))
            if r:
                f.acc(mode,deg-lo,f.mul(c,f.power(z,m)),u*M*m)
            else:
                dz=sum(h*(2*j-1) for h,j in zip(self.d,xi))
                assert M*(2*m-1)<=dz<M*(2*m+1)
                f.acc(tails[m],deg,c,0)
        poly=[0]*(K+1)
        for m,s in tails.items():
            poly=f.plus(poly,f.conv(s,f.monomial(f.power(z,m),m*M*u,K)))
        # J(Z)=theta(Z)/(1-Z) directly from its Laurent polynomial.
        Js=[0]*(K+1)
        for l in range(K+2):
            if tri(l+1)>K:break
            for b in range(-l,l+1):
                f.acc(Js,tri(l+1),f.mul(f.c(sg(l)),f.power(z,b)),u*M*b)
        th=f.theta(z,K-lo,v=u*M)
        trace=f.div(f.plus(f.conv(th,mode),[0]*(-lo)+f.conv(Js,poly)),self.euler)
        assert self.direct(A,R,g0,u,False)[:K-lo+1]==trace
        if z==1 and not u:
            dt=[0]*(K+1)
            for m,s in tails.items():dt=f.plus(dt,s,m)
            dt=f.plus([0]*(-lo)+dt,mode,-1)
            assert self.direct(A,R,g0,u,True)==dt
        return mode,tails

    def direct_pair(self,j,k,I,g0,u):
        f,M,K,lo=self.f,self.M,self.K,self.lo
        z=f.power(g0,M)
        ex=int(z==1 and u!=0)
        N=K-lo+ex
        B=self.B
        mj,mk=self.m(j[0],N),self.m(k[0],N)
        Dj,Dk=(self.direct(A,R,g0,u,False) for A,R in (j,k))
        tI,tB=f.theta(I,N),f.theta(B,N)
        if z==1 and not u:
            assert Dj==[0]*(-lo)+mj[:K+1] and Dk==[0]*(-lo)+mk[:K+1]
            Dj,Dk=(self.direct(A,R,g0,u,True) for A,R in (j,k))
            ordinary=f.plus(f.conv(f.theta(I,N,True),tB),
                            f.conv(tI,f.theta(B,N,True)),-1)
            ordinary=f.conv(ordinary,mj,mk)
            num=f.plus([0]*(-lo)+ordinary[:K+1],
                       f.conv(tI,tB,f.plus(f.conv(Dj,mk),f.conv(Dk,mj),-1)))
            return f.div(num,f.theta(1,N,True))
        plus=f.conv(f.theta(f.mul(I,z),N,v=M*u),tB,Dj,mk)
        minus=f.conv(tI,f.theta(f.mul(B,z),N,v=M*u),Dk,mj)
        den=f.theta(z,N,v=M*u)
        diff=f.plus(plus,minus,-1)
        assert not any(diff[:ex]) and not any(den[:ex])
        # Each anchor is separately compared with its angular expansion
        # in angular().  Divide the cleared difference here.
        return f.div(diff[ex:],den[ex:])

    @lru_cache(None)
    def pair(self,j,k,I,g0,u):
        f,M,K,lo=self.f,self.M,self.K,self.lo
        B=self.B
        assert f.mul(I,j[1])==f.mul(B,k[1])
        z=f.power(g0,M);N=K-lo
        direct=self.direct_pair(j,k,I,g0,u)
        bj,dsj=self.angular(*j,g0,u)
        bk,dsk=self.angular(*k,g0,u)
        first=f.conv(f.theta(f.mul(I,z),N,v=M*u),f.theta(B,N),bj,self.m(k[0],N))
        second=f.conv(f.theta(I,N),f.theta(f.mul(B,z),N,v=M*u),bk,self.m(j[0],N))
        # Combine the two infinite geometric tails term by term.  Once the
        # two endpoint sums are grouped by their integer starts, the signed
        # indicator is a finite interval independently of the units.
        pend=[0]*(K+1)
        moment=[0]*(K+1)
        angles=[l for l in range(-K-2,K+3) if tri(l)<=K]
        powers=defaultdict(lambda:[0]*(K+1))
        for mj,aj in dsj.items():
            for mk,ak in dsk.items():
                v=f.conv(aj,ak)
                for l in angles:
                    for l0 in angles:
                        d=tri(l)+tri(l0)
                        if d>K:continue
                        a=mj+l
                        b=mk+l0
                        c=f.product(f.c(sg(l+l0)),f.power(I,l),f.power(B,l0))
                        v1=[0]*d+f.scale(v[:K+1-d],c)
                        self.tails+=int(a!=b)
                        self.horizon=max(self.horizon,abs(a),abs(b))
                        for H in range(min(a,b),max(a,b)):
                            # In the half-integer notation H=w+ell or w+ell0.
                            diff=int(H>=a)-int(H>=b)
                            assert diff in (1,-1)
                            powers[H]=f.plus(powers[H],v1,diff)
                        moment=f.plus(moment,v1,b-a)
        for H,row in powers.items():
            pend=f.plus(pend,f.conv(row,f.monomial(f.power(z,H),M*u*H,K)))
        if z==1 and not u:assert pend==moment
        ans=f.div(f.plus(f.plus(first,second,-1),[0]*(-lo)+pend),self.euler)
        assert ans==direct,(self.M,j,k,I,g0,u,direct,ans)
        self.local+=1
        self.nonzero+=int(any(ans))
        return ans

    def local_examples(self):
        # Distinct deformed row data, with I=1 and k,j independent
        # modulo the one obligatory angular identity. At a singular
        # normalization product the *cleared* identity is still tested.
        f,M=self.f,self.M
        star=self.d.index(1)
        for seed in (0,1,2):
            def anchor(h):
                R=f.power(f.g,h)
                aa=[f.power(f.g,(j+2)*h+seed) for j in range(len(self.A))]
                aa[star]=1
                aa[star]=f.product(f.power(R,M),
                       *(f.power(c,-d) for c,d in zip(aa,self.d)))
                return tuple(aa),R
            j=anchor(seed+1)
            k=anchor(seed+1-M if seed==0 else 3*seed+2)
            I=f.product(self.B,k[1],f.power(j[1],-1))
            for g0,u in [(1,0),(1,1),(f.g,0),(f.g,-1)]:
                self.pair(j,k,I,g0,u)

    def orbit(self,xis):
        f,M,r,K,lo=self.f,self.M,self.r,self.K,self.lo
        n=K-lo
        known=f.conv(self.m(self.A,n),self.m(self.A,n),f.theta(self.B,n))
        for j in range(M):
            for k in range(M):
                assert f.power(self.B,k+1-j)==f.product(self.B,f.power(self.B,k),f.power(self.B,-j))
        for a in xis:
            # xi is an M-th root, potentially incompatible at order r.
            xi=f.power(f.g,r*a)
            b=f.power(xi,-r)
            D=next(t for t in range(1,M+1) if f.power(b,t)==1)
            assert (M//r)%D==0
            # Derivative in a compatible theta frame, summed before
            # dividing by the scalar, so no 1/2 in characteristic two.
            acc=[0]*(K+1)
            skipped=[0]*(K+1)
            for i in range(M):
                y=f.power(self.B,i)
                c=f.product(f.power(xi,-i*i),f.power(self.sqrtB,-i))
                acc=f.plus(acc,f.scale(f.theta(y,K,True),c))
                skipped=f.plus(skipped,f.scale(f.theta(y,K),c))
            assert not any(skipped)
            C=f.div(acc,f.theta(1,K,True))
            assert any(C),(M,r,a,'increase truncation')
            if not a:
                shift=(r*r-1)//8
                num=[0]*(K+1)
                for j,x in enumerate(f.lam(K)):
                    if shift+j*r*r<=K:num[shift+j*r*r]=f.mul(f.c(M*r*sg((r-1)//2)),x)
                assert C==f.div(num,f.lam(K))
            weights=[[1]*M]
            if D>1:
                root=f.power(b,1)
                weights.extend([[int(j%D==0) for j in range(M)],
                                [f.power(root,j) for j in range(M)]])
            for x in range(-r,M+r+1):
                g0=f.power(f.g,x%r)
                for w in weights:
                    ans=[0]*(n+1)
                    for j in range(M):
                        aa=(self.A,f.power(self.B,j))
                        for k in range(M):
                            i=k+1-j
                            ab=(self.A,f.power(self.B,k))
                            I=f.power(self.B,i)
                            raw=self.pair(aa,ab,I,g0,0)
                            coef=f.product(w[j],f.power(xi,-i*i-2*x*(k+1)),
                                           f.power(self.sqrtB,-i))
                            ans=f.plus(ans,f.scale(raw,coef))
                    ans=f.div(ans,known)
                    expected=[0]*(K+1)
                    if x%r==0:
                        u=x//r
                        weight=0
                        for j in range(M):
                            weight=f.add(weight,f.mul(w[j],f.power(b,2*u*j)))
                        expected=f.scale(C,f.mul(weight,f.power(b,-r*u*u)))
                    assert ans==[0]*(-lo)+expected,(self.M,r,a,x,w,ans,expected)
                    self.orbits+=1
                    self.order+=int(any(expected))
            print('  twist',a,'defect order',D,'C',C,flush=True)


def run():
    # delta^2=M^2+1. tvec generates the literal product-one row
    # specialization A_i=B^{t_i}; B is the base Tate parameter of order r.
    tests=[
        (2,3,3,(1,1,2,2),(1,-1,1,-1),3,[0,1,2]),
        (19,3,3,(1,1,2,2),(1,-1,1,-1),3,[0,1,2]),
        (2,5,5,(1,1,2,2,4),(1,-1,-1,-1,1),3,[0,1]),
        (101,5,5,(1,1,2,2,4),(1,-1,-1,-1,1),3,[0,1]),
        (2,9,3,(1,1,4,8),(1,-1,2,-1),2,[0,1,3]),
        (109,9,3,(1,1,4,8),(1,-1,2,-1),2,[0,1,3]),
        (197,7,7,(2,1,3,6),(1,1,1,-1),1,[1]),
        (727,11,11,(3,1,1,1,1,1,3,3,3,9),(1,1,-25,1,1,1,1,1,1,1),0,[]),
    ]
    counts=[0]*6
    for p,M,r,d,t,K,xis in tests:
        z=Test(p,M,r,d,t,K)
        print('char',p,'M',M,'r',r,'K',K,'terms',len(z.rows),flush=True)
        z.local_examples()
        if xis:z.orbit(xis)
        v=(z.local,z.nonzero,z.orbits,z.order,z.tails,z.calls)
        counts=[a+b for a,b in zip(counts,v)]
        print('  counts',v,'max |endpoint|',z.horizon,flush=True)
    print('TOTAL local, nonzero local, orbit, nonzero orbit, signed intervals, preimages',counts)


if __name__=='__main__':run()
