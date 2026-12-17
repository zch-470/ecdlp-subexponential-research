"""Fixed small complex tori, with the base logarithm tau/r.
The normalized large trace is evaluated over the entire division fiber,
not by the signed angular expansion.  Requires mpmath.
"""
from mpmath import mp

mp.dps=96
pi=mp.pi
ii=mp.j
def e(z):return mp.exp(2*pi*ii*z)
def sign(v):return -1 if v&1 else 1


def run_fixture(M,r,delta,tvec,twists,xvalues):
    tau=(mp.mpf(23)+89*ii)/100
    p=tau/r
    T=(mp.mpf(17)+13*ii)/100
    smallq=e(tau/2)
    c=pi*mp.jtheta(1,0,smallq,1)
    def h(z,der=0):
        # Period reduction for high imaginary arguments avoids truncation
        # loss in the Jacobi series. h(0)=0, h'(0)=1.
        b=int(mp.nint(mp.im(z)/mp.im(tau)))
        x=z-b*tau
        a=int(mp.nint(mp.re(x)))
        x-=a
        scalar=sign(a+b)*e(-b*b*tau/2-b*x)/c
        val=mp.jtheta(1,pi*x,smallq)
        if not der:return scalar*val
        return scalar*(pi*mp.jtheta(1,pi*x,smallq,1)-2*pi*ii*b*val)
    assert abs(h(0,1)-1)<mp.mpf('1e-88')
    assert sum(d*d for d in delta)==M*M+1
    assert sum(d*t for d,t in zip(delta,tvec))==0
    star=delta.index(1)
    def origins(j):
        a=[T*n for n in tvec]
        a[star]+=M*j*p
        return a
    rows=[origins(j) for j in range(M)]
    m=[mp.fprod(h(x) for x in row) for row in rows]
    assert min(abs(x) for x in m)>mp.mpf('1e-30')
    def anchor(j,z,origin=False):
        # At origin compute n'_j(0). Otherwise evaluate n_j(z).
        norm=rows[j]
        values=[]
        for b in range(M):
            for a in range(M):
                x=z+a+b*tau
                y=x/M
                if origin and a==b==0:
                    values.append(mp.fsum(d*h(s,1)/h(s) for s,d in zip(norm,delta))/M)
                    continue
                transport=e(b*b*tau+2*b*z+b*j*p)
                product=mp.fprod(h(u+d*y) for u,d in zip(norm,delta))
                values.append(transport*h(x,int(origin))*product/(M*m[j]*h(y)))
        return mp.fsum(values)
    Hp=h(p)
    indices=range(2-M,M+1)
    base={i:h(i*p) for i in indices}
    hp={i:h(i*p,1) for i in indices}
    jet=[anchor(j,mp.mpc(0),True) for j in range(M)]
    analytic={(j,k):hp[k+1-j]+base[k+1-j]*(jet[j]-jet[k]-h(p,1)/Hp)
              for j in range(M) for k in range(M)}
    # gamma h(p)^(-1) is the compatible root for the primitive period tau.
    gamma=-e(-tau/(2*r*r))
    eps=(1+ii)*mp.mpf('1e-22')
    def raw(z):
        F=[anchor(j,z) for j in range(M)]
        shifted={i:h(i*p+z) for i in indices}
        first={(j,k):shifted[k+1-j]*F[j]/h(z)
               for j in range(M) for k in range(M)}
        factor=h(p+z)/Hp/h(z)
        second={(j,k):base[k+1-j]*F[k]*factor
                for j in range(M) for k in range(M)}
        return first,second
    # Use a symmetric value at every zero of the denominator, including
    # nontrivial periods.  No analytic hit formula is used in this step.
    largest=mp.mpf(0); trials=0; nonzero=0; hits=0
    def compare(a,b):
        nonlocal largest
        err=abs(a-b)/max(1,abs(b))
        largest=max(largest,err)
        assert err<mp.mpf('1e-34'),(a,b,err)
    for x in xvalues:
        if x%r:
            left,right=raw(x*p)
            quotient={t:left[t]-right[t] for t in left}
        else:
            L1,R1=raw(x*p+eps)
            L2,R2=raw(x*p-eps)
            quotient={t:(L1[t]-R1[t]+L2[t]-R2[t])/2 for t in L1}
        if x==0:
            for pair,v in quotient.items():compare(v,analytic[pair])
        for a in twists:
            xi=e(mp.mpf(a)/M)
            b=xi**(-r)
            C=mp.fsum((xi*gamma)**(-j*j)*
               (hp[j]+2*pi*ii*j/r*base[j]) for j in range(M))
            assert abs(C)>mp.mpf('1e-27')
            if not x:
                print('  twist',a,'C',mp.nstr(C,22),flush=True)
            weights=[[1]*M]
            if abs(b-1)>mp.mpf('1e-30'):
                assert abs(b**3-1)<mp.mpf('1e-89')
                weights.extend([[int(j%3==0) for j in range(M)],
                                [b**j for j in range(M)]])
            for w in weights:
                co={(j,k):w[j]*gamma**(-2*x*x)*(xi*gamma)**(-(k+1-j)**2-2*x*(k+1))
                    for j in range(M) for k in range(M)}
                ans=mp.fsum(co[t]*quotient[t] for t in co)
                target=mp.mpc(0)
                if x%r:
                    compare(mp.fsum(co[t]*left[t] for t in co),0)
                    compare(mp.fsum(co[t]*right[t] for t in co),0)
                else:
                    u=x//r
                    target=C*b**(-u*u*r)*mp.fsum(w[j]*b**(2*u*j) for j in range(M))
                    hits+=1
                compare(ans,target)
                nonzero+=int(abs(target)>mp.mpf('1e-25'))
                trials+=1
    print('M',M,'r',r,'pair jets',M*M,'orbit tests',trials,'at periods',hits,
          'nonzero',nonzero,'worst error',mp.nstr(largest,6),flush=True)


if __name__=='__main__':
    run_fixture(3,3,(1,1,2,2),(1,-1,1,-1),[0,1,2],[0,1,2,3,-3])
    run_fixture(9,3,(1,1,4,8),(1,-1,2,-1),[0,1,3],[0,1,3,6,9,-3])
