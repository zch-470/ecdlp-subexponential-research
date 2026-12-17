"""Paired Laurent tails in the double shear with exact toy Tate preimages.

Run beside check_huge_trace.py, standard library only. Not a log solver.
"""
from collections import defaultdict
from random import Random

from check_huge_trace import Ops, sg, tri, support, check_chart


def shifted(values,lo,N):
    assert not any(j<lo and c for j,c in values.items())
    return [values.get(lo+i,0) for i in range(N+1)]


def addto(row,v,factor=1,offset=0):
    for j,val in enumerate(v):
        if j+offset<len(row):row[j+offset]+=factor*val


def theta_product(ring,A,N):
    out=ring.unit(1,0,N)
    for c,v in A:out=ring.conv(out,ring.theta(c,0,v,N))
    return out


def build(ring,delta,chart,I,seed):
    # Construct literal short row identities from the radix matrix.
    p,M=ring.p,ring.M
    B,aa,crows=chart
    s=len(aa);h=len(delta)
    assert sum(u*B**j for j,u in enumerate(aa))==M
    assert delta[s-1]==1
    # t has all entries nonzero and delta dot t = 0.
    t=[1]*h;t[s-1]=1-sum(delta)
    assert sum(u*v for u,v in zip(t,delta))==0 and all(t)
    rng=Random(seed)
    def randunit():return rng.randrange(1,p),rng.randrange(-2,3)
    def prod(*pairs):
        x,y=1,0
        for (a,b),j in pairs:
            x=x*pow(a,j,p)%p;y+=b*j
        return x,y
    first=[randunit() for _ in range(s)]
    T=(2,1)
    # Xj, Xk tied by J_k = J_j+2i.
    Y=[randunit() for _ in range(s)]
    second=[prod((a,1),(b,2)) for a,b in zip(first,Y)]
    second[0]=prod((first[0],1),(I,2))
    def rows(x):
        a=[prod((x[i],B),(x[i+1],-1),(T,t[i])) for i in range(s-1)]
        a.append(prod(*zip(x,aa),(T,t[s-1])))
        a.extend(prod((T,t[i])) for i in range(s,h))
        assert prod(*zip(a,delta))==prod((x[0],M))
        return a,x[0],x
    return rows(first),rows(second),t,T


def direct_shear(ring,delta,j,k,I,z0,vu,lo):
    p,M,K=ring.p,ring.M,ring.K
    z=pow(z0,M,p); zv=M*vu
    singular=z==1 and vu==0
    extra=int(z==1 and not singular)
    r=Ops(p,M,K+extra)
    N=K-lo+extra
    Aj,Rj=j[:2];Ak,Rk=k[:2]
    mj=theta_product(r,Aj,N);mk=theta_product(r,Ak,N)
    cv=r.conv
    if singular:
        Dj=shifted(r.direct(delta,Aj,Rj,1,0,True),lo,N)
        Dk=shifted(r.direct(delta,Ak,Rk,1,0,True),lo,N)
        assert shifted(r.direct(delta,Aj,Rj,1,0),0,K)==mj[:K+1]
        assert shifted(r.direct(delta,Ak,Rk,1,0),0,K)==mk[:K+1]
        a=r.theta(I[0],0,I[1],N)
        da=r.theta(I[0],0,I[1],N,deriv=True)
        num=[0]*(N+1)
        addto(num,cv(cv([x-2*y for x,y in zip(a,da)],mj),mk),offset=-lo)
        addto(num,cv(cv(a,mj),Dk))
        addto(num,cv(cv(a,mk),Dj),-1)
        return r.div(num,r.J(1,0,N))
    Fj=shifted(r.direct(delta,Aj,Rj,z0,vu),lo,N)
    Fk=shifted(r.direct(delta,Ak,Rk,z0,vu),lo,N)
    pj=r.theta(I[0]*z%p,0,I[1]+zv,N)
    pk=r.theta(I[0]*pow(z,-1,p)%p,0,I[1]-zv,N)
    num=cv(cv(pj,Fj),mk)
    addto(num,cv(cv(cv(r.unit(z,zv,N),pk),Fk),mj),-1)
    den=r.theta(z,0,zv,N)
    if extra:
        assert num[0]%p==0 and not den[0]
    return r.div(num[extra:],den[extra:])


def angular_shear(ring,delta,j,k,I,z0,vu,lo,rows):
    p,M,K=ring.p,ring.M,ring.K
    z=pow(z0,M,p);zv=M*vu
    N=K-lo
    cv=ring.conv
    ans=[0]*(N+1)
    tails=defaultdict(lambda:[0]*(K+1))
    for (A,R,_),other,side in [(j,k[0],1),(k,j[0],-1)]:
        opposite=theta_product(ring,other,N)
        short=[0]*(N+1)
        pole=defaultdict(lambda:[0]*(K+1))
        for r,xi,m,E,sign in rows:
            c=sign*pow(R[0],r,p)%p
            v=r*R[1]
            for l,(a,g) in zip(xi,A):
                c=c*pow(a,l,p)%p
                v+=g*l
            if r==0:
                ring.add(pole[m],E,c,v)
            else:
                ring.add(short,E-lo,c*pow(z,m,p)%p,v+m*zv)
        weight=ring.theta(I[0]*pow(z,side,p)%p,0,I[1]+side*zv,N)
        block=cv(cv(short,weight),opposite)
        if side<0: block=cv(block,ring.unit(z,zv,N))
        addto(ans,block,side)
        # At r=0 the Laurent labels after the two ordinary theta factors
        # are m+l and m+1-l respectively.  Only their upper tails cancel.
        for l in range(-K-2,K+3):
            if tri(l)>K:continue
            u=[0]*(K+1)
            ring.add(u,tri(l),sg(l)*pow(I[0],l,p),l*I[1])
            u=cv(u,opposite[:K+1])
            for m,f in pole.items():
                L=m+(l if side>0 else 1-l)
                addto(tails[L],cv(u,f),side)
    cumul=[0]*(K+1)
    moments=[0]*(K+1)
    pol=[0]*(K+1)
    for m in range(min(tails),max(tails)+1):
        addto(cumul,tails[m])
        addto(moments,tails[m],-m)
        vals=ring.unit(pow(z,m,p),m*zv,K)
        addto(pol,cv(cumul,vals))
    assert not any(x%p for x in cumul)
    if z==1 and zv==0:
        assert all((a-b)%p==0 for a,b in zip(pol,moments))
    addto(ans,pol,offset=-lo)
    return ring.div(ans,ring.J(1,0,N))


def run():
    cases=[
        (3,13,(1,)*10,0,(3,[0,1],[[0,1]]*8)),
        (5,31,(1,1,2,1,1,3,3),1,(3,[2,1],[[0,k] for k in [2,1,1,3,3]])),
        (7,29,(1,1,3,3,2,1,5),1,(5,[2,1],[[0,k] for k in [3,3,2,1,5]])),
        (15,31,(5,1,1,9,9,6,1),1,(3,[0,2,1],[[1,4,0],[1,4,0],[1,1,0],[0,1,0]])),
        (5,31,(1,1,2,1,1,3,3),2,(3,[2,1],[[0,k] for k in [2,1,1,3,3]])),
    ]
    count=nonzero=unitchecks=0
    for M,p,delta,K,chart in cases:
        ring=Ops(p,M,K)
        lo=-((len(delta)+7)//8+2)
        rows=support(delta,M,K)
        B,aa,cr=chart
        s=len(aa)
        for seed,I in [(1,(1,0)),(2,(3,1)),(3,(5,-1))]:
            j,k,t,T=build(ring,delta,chart,I,seed)
            # Equation (11) in the integral (sharp) gauge.
            for r,xi,m,E,sign in rows:
                for A,R,cols in [j,k]:
                    c=pow(R[0],r,p);v=r*R[1]
                    for (a,g),l in zip(A,xi):c=c*pow(a,l,p)%p;v+=g*l
                    b0=sum(u*w for u,w in zip(t,xi))
                    cc=pow(T[0],b0,p);vv=b0*T[1]
                    for i,(a,g) in enumerate(cols):
                        h=aa[i]*xi[s-1]+(B*xi[i] if i<s-1 else 0)-(xi[i-1] if i else 0)+(r if not i else 0)
                        cc=cc*pow(a,h,p)%p;vv+=g*h
                    assert (c,v)==(cc,vv)
                    unitchecks+=1
            for z0,vu in [(1,0),(1,1),(2,0),(3,-1)]:
                direct=direct_shear(ring,delta,j,k,I,z0,vu,lo)
                angular=angular_shear(ring,delta,j,k,I,z0,vu,lo,rows)
                assert direct==angular,(M,K,I,z0,vu,direct,angular)
                count+=1
                nonzero+=int(any(direct))
        print('checked M',M,'K',K,'support',len(rows),flush=True)
    print('paired shear tests',count,'nonzero',nonzero,'unit chart tests',unitchecks)


if __name__=='__main__':run()
