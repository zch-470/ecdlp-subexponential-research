"""Cross-check long-model asymmetric weighted characters by literal finite sums."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from small_models import *
import numpy as np
from itertools import product
from math import prod


def canonical(E,P,r):
    a1=E.a[0]
    Q=[E.mul(i,P) for i in range(r)]
    S=[E.slope(Q[i],P) for i in range(1,r-1)]
    C=[E.F(0)]*r
    C[1]=(sum(S)-a1)/E.F(r)
    for j,s in enumerate(S,1):
        C[j+1]=C[j]+C[1]-s
    for i in range(1,r):
        assert C[i]+C[-i]==-a1
        for j in range(1,r):
            if (i+j)%r:
                assert C[i]+C[j]-C[(i+j)%r]==E.slope(Q[i],Q[j])
    return C


def basis_probes(E,P,e0,rp,M,b,D,star):
    if rp==1:return 1,1,1
    assert D%rp==0
    Q=E.mul(e0,P)
    delta=[1]
    while sum(t*t for t in delta)<M:delta.append(isqrt(M-sum(t*t for t in delta)))
    W=E.net(Q)
    W0=E.net(P)
    c=W0(e0)
    def basis(m):
        assert W(m)==W0(e0*m)/c**(m*m)
        return (W(m)*W(m+1)**2*W(m-2) if star else W(2*m),
                W(m)**4,W(m)**2*W(m+1)*W(m-1),W(m+1)**2*W(m-1)**2)
    values=[[basis(d*j) for j in range(2*rp)] for d in delta]
    nu=E.period(M,W)[2]
    scalar=[nu**(-4*j*j) for j in range(2*rp)]
    char=[[(b**(k*(D//rp)))**j for j in range(rp)] for k in range(rp)]
    seen=set()
    n=0
    for eps in product(range(4), repeat=len(delta)):
        w=scalar.copy()
        for i,c0 in enumerate(eps):
            w=[x*z[c0] for x,z in zip(w,values[i])]
        assert w[:rp]==w[rp:]
        for k,zs in enumerate(char):
            if k not in seen and sum(x*y for x,y in zip(w,zs))!=0:
                seen.add(k)
        n+=1
    return n,len(seen),rp


@lru_cache(None)
def field_tables(p,m):
    E=ToyCurve(p,m,(1,0,0,0,1) if p==2 else (0,1,0,0,1))
    d=E.elements
    q=E.q
    add=np.array([[E.idx(x+y) for y in d] for x in d],dtype=np.int32)
    mul=np.array([[E.idx(x*y) for y in d] for x in d],dtype=np.int32)
    sub=np.array([[E.idx(x-y) for y in d] for x in d],dtype=np.int32)
    digits=np.array([list(map(int,t.to_list())) for t in d],dtype=np.int32)
    return add,mul,sub,digits


def verify(p,m,ids,xy,M,mu_id):
    E=ToyCurve(p,m,ids)
    P=tuple(E.elements[i] for i in xy)
    mu=E.elements[mu_id]
    r,b,D,R,e0,rp,S=E.params(P,M,mu)
    assert M%(r*r)==0
    W=E.net(P)
    C=canonical(E,P,r)
    @lru_cache(None)
    def H(n):
        return C[n%r]*W(n) if n%r else E.period(n,W)[0]
    @lru_cache(None)
    def f(n):return mu**(-n*n)*W(n)
    @lru_cache(None)
    def g(n):return mu**(-n*n)*H(n)
    for n in range(-M,M):
        assert f(-n)==-f(n) and g(-n)==g(n)+E.a[0]*f(n)
        assert f(n+M)==f(n) and g(n+M)==g(n)
        assert f(n+r)==f(n)*b**(r+2*n) and g(n+r)==g(n)*b**(r+2*n)
    G=sum(g(i) for i in range(M))
    assert G!=0
    for u in range(D):
        z=b**(2*u)
        assert sum(z**i*f(i) for i in range(M))==0
        assert sum(z**i*g(i) for i in range(M))==b**(-r*u*u)*G
    original=basis_probes(E,P,e0,rp,M,b,D,False)
    star=basis_probes(E,P,e0,rp,M,b,D,True)
    assert star[1]==rp
    if p != 2: assert original[1]==rp
    # Field-table indexing is used only to evaluate the entire small cube.
    add,mul,sub,digits=field_tables(p,m)
    J=np.arange(M)
    K=J[None,:]
    I=K+1-J[:,None]
    wn=np.array([E.idx(W(i)) for i in range(-3*M,3*M+1)])
    hn=np.array([E.idx(H(i)) for i in range(-3*M,3*M+1)])
    powers=np.array([E.idx(mu**i) for i in range(E.q-1)])
    entries=[]
    for j in range(M):
        l=1 if (j-1)%r else 2
        t=j-l
        entries.append((l,t,(W(l)*W(t))**(-1)))
    delta={}
    for x in range(M):
        N=np.array([E.idx(W(x+l)*W(x+t)*v) for l,t,v in entries])
        X=wn[3*M+x+I]
        Y=wn[3*M+I]
        Z=wn[3*M+x+1]
        first=mul[X,N[:,None]]
        second=mul[Y,mul[N[None,:],Z]]
        if x%r:
            raw=sub[first,second]
            inv=E.idx(W(x)**(-1))
        else:
            assert np.array_equal(first,second)
            L=np.array([E.idx((H(x+l)*W(x+t)+W(x+l)*H(x+t))*v) for l,t,v in entries])
            dfirst=add[mul[hn[3*M+x+I],N[:,None]],mul[X,L[:,None]]]
            dsecond=mul[Y,add[mul[L[None,:],Z],mul[N[None,:],hn[3*M+x+1]]]]
            raw=sub[dfirst,dsecond]
            inv=E.idx(H(x)**(-1))
        weighted=mul[mul[raw,inv],powers[(-I**2-2*x*(K+1))%(E.q-1)]]
        # Add field coefficient vectors by weight label j mod rp.
        vec=digits[weighted].reshape((-1,rp,M,m)).sum(axis=(0,2))%p
        coeff=tuple(E.F(list(map(int,v))) for v in vec)
        if x%r:assert all(t==0 for t in coeff)
        else:
            u=x//r
            scalar=H(x)**2*b**(-r*u*u)*G
            pred=tuple(scalar*sum(b**(2*u*j) for j in range(c,M,rp)) for c in range(rp))
            assert pred==coeff,(p,m,P,x,coeff,pred)
            delta[x]=tuple(E.idx(t) for t in coeff)
        assert (sum(coeff)!=0)==(x%R==0)
        assert any(c!=0 for c in coeff)==(x%S==0)
    print('q',E.q,'model',ids,'P',xy,'M r μ b D R e rprime S G',M,r,mu_id,E.idx(b),D,R,e0,rp,S,E.idx(G),
          'B',original,'B*',star,flush=True)
    if E.q==4 or E.q==243:print('  delta examples',dict(list(delta.items())[:2]),flush=True)
    return M,M**3,original[0],star[0],rp


CASES=[
    (2,2,(0,0,2,0,0),(0,0),9,1),
    (2,4,(1,0,0,0,6),(7,9),9,1),
    (2,4,(1,0,0,0,8),(2,0),25,1),
    (2,6,(1,0,0,0,1),(22,41),49,1),
    (2,6,(1,0,0,0,2),(48,11),9,9),
    (2,6,(1,0,0,0,2),(32,4),81,11),
    (3,3,(0,2,0,0,18),(6,4),169,2),
    (3,4,(0,1,0,0,2),(3,11),25,21),
    (3,5,(0,2,0,0,2),(46,134),121,1),
    (2,4,(1,0,0,0,6),(7,9),45,2),
    (2,4,(1,0,0,0,8),(2,0),75,2),
    (2,6,(1,0,0,0,1),(22,41),147,6),
    (2,6,(1,0,0,0,2),(48,11),63,1),
    (2,6,(1,0,0,0,2),(48,11),63,3),
    (2,6,(1,0,0,0,2),(48,11),9,7),
    (2,4,(0,0,1,1,0),(0,0),25,1),
    (3,5,(0,2,0,0,2),(46,134),121,9),
]
if __name__=='__main__':
    rows=[verify(*t) for t in CASES]
    print('Totals x, double sums, original probes, modified probes, required characters',list(map(sum,zip(*rows))))
