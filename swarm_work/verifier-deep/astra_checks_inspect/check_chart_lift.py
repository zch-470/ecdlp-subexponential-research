"""Independent finite checks for Sections 2, 7 and 8. Only toy integer/finite rings."""
from functools import lru_cache
from itertools import product
from math import prod
from random import Random


def dot(x,y):
    return sum(u*v for u,v in zip(x,y))


def plus(x,y):
    return tuple(u+v for u,v in zip(x,y))


def diff(x,y):
    return tuple(u-v for u,v in zip(x,y))


def times(c,x):
    return tuple(c*u for u in x)


def four(k):
    r=int(k**0.5)
    pairs={i*i+j*j:(i,j) for i in range(r+1) for j in range(i+1)}
    return next(pairs[m]+pairs[k-m] for m in pairs if k-m in pairs)


def data(M,B):
    a=[]
    n=M
    while n:
        a.append(n%B)
        n//=B
    s=len(a)
    d=[M//(B**(i+1)) for i in range(s-1)]+[1]
    extra=[M-((M+B-1)//B)]
    rest=M*M+1-dot(d,d)-extra[0]**2
    assert rest>=0
    power=1
    while rest:
        extra+=list(times(power,four(rest%(B*B))))
        rest//=B*B
        power*=B
    delta=tuple(d+extra)
    assert dot(delta,delta)==M*M+1
    a=tuple(a)
    A=tuple(tuple(B*(j==i)-(j==i+1) for j in range(s)) for i in range(s-1))+(a,)
    assert tuple(dot(d,row) for row in zip(*A))==(M,)+(0,)*(s-1)
    c=[]
    for v in extra:
        row=[]
        for t in d:
            row.append(v//t)
            v%=t
        assert v==0 and max(row)<=2*B
        c.append(tuple(row))
    return delta,A,c


def chart_test():
    rng=Random(2971)
    count=0
    for B in (5,17,65):
        for M in (B,B+4,B**2+2,B**3-2,B**13+12*B+2, B**30-4):
            delta,A,c=data(M,B)
            g=len(A)
            h=len(delta)
            for _ in range(150):
                # Twice the original half-integer angular indices n_i,v,H.
                n2=tuple(2*rng.randrange(-5,6)+1 for _ in delta)
                nu=rng.randrange(-5,6)
                b=rng.randrange(M)
                r=M*nu+b
                H2=2*rng.randrange(-10,11)+1
                v2=M*(H2-2*b)-dot(delta,n2)
                assert v2%2==1
                z2=diff(n2,times(2*nu,delta))
                l=tuple((x+1)//2 for x in z2)
                q=tuple(dot(l,row)+r*(j==0) for j,row in enumerate(zip(*A)))
                pp=tuple(l[g+i]-dot(row,l) for i,row in enumerate(c))
                rec=[0]*h
                rec[g-1]=l[g-1]
                for j in range(g-1,0,-1):
                    rec[j-1]=A[-1][j]*rec[g-1]+(B*rec[j] if j<g-1 else 0)-q[j]
                rr=q[0]-B*rec[0]-A[-1][0]*rec[g-1]
                for i,row in enumerate(c):
                    rec[g+i]=pp[i]+dot(row,rec)
                assert tuple(rec)==l and rr==r
                nscaled=plus(times(M,z2),times(2*r,delta)) # 2M n'
                vscaled=M*M*H2-dot(delta,nscaled)
                assert vscaled==M*v2-2*b
                assert ((nu>=0)-(v2<0))==((r>=0)-(vscaled<=-M))
                e8=dot(z2,z2)-h+4*r*H2-4*r*r
                e_old8=(dot(n2,n2)-h+4*nu*nu+4*nu*v2+4*b*b+4*b*(H2-2*b))
                assert e8%8==0 and e8==e_old8
                assert (e8+h)*M*M==dot(nscaled,nscaled)+4*r*r+4*r*vscaled
                assert (sum((x+1)//2 for x in n2)+nu+b-sum(l)-r)%2==0
                if r==0:
                    assert (H2-1)%2==0
                count+=1
    return count


def tails():
    total=0
    for M in (5,17,53):
        for t1,t2,q in product(range(-5,6),range(-5,6),range(-4,5)):
            # t1,t2 are dot(delta,z) and n indexes.
            def half_min(t):
                m=(2*t+1-M+2*M-1)//(2*M)
                assert 1<=M*(2*m+1)-2*t <2*M+1
                return m
            a=q+half_min(t1)
            b=1-q+half_min(t2)
            for z in (1,2,11):
                value=sum(((i>=a)-(i>=b))*pow(z,i,29) for i in range(-20,21))%29
                if z==1:
                    assert value==(b-a)%29
                else:
                    assert (value*(1-z)-pow(z,a,29)+pow(z,b,29))%29==0
                total+=1
    return total


def determinant(A):
    # Exact Bareiss over the integers before reducing to a composite modulus.
    A=[row[:] for row in A]
    sign,last=1,1
    for k in range(len(A)-1):
        p=next((i for i in range(k,len(A)) if A[i][k]),None)
        if p is None:return 0
        if p!=k:
            A[k],A[p]=A[p],A[k]
            sign=-sign
        u=A[k][k]
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                v=A[i][j]*u-A[k][j]*A[i][k]
                assert v%last==0
                A[i][j]=v//last
            A[i][k]=0
        last=u
    return sign*A[-1][-1]


def net(columns,Q):
    # General short-Weierstrass normalization of v1 by the confluent formula.
    r=len(columns)
    e=(1,)+(0,)*(r-1)
    def inv(v):return pow(v,-1,Q)
    def mul(x,y):
        return [sum(x[j]*y[i-j] for j in range(i+1))%Q for i in range(len(x))]
    def leaf(v):
        k=sum(abs(x) for x in v)
        if k==0:return 0
        num=den=1
        mat=[]
        for i,n in enumerate(v):
            m=abs(n)
            if not m:continue
            eps=1 if n>0 else -1
            x,y=columns[i]
            h=m*(m-1)//2
            num*=(-1)**h*eps**(m*k+m*sum(abs(a) for a in v[i+1:]))*(-eps*2*y)**h
            for j in range(i+1,r):
                if n*v[j]>0:
                    den*=pow(columns[j][0]-x,m*abs(v[j]),Q)
            # coefficients of y(x+w) for y^2=x^3+x+7.
            yy=[eps*y%Q]
            for t in range(1,m):
                rhs=[0,3*x*x+1,3*x,1][t]
                yy.append((rhs-sum(yy[j]*yy[t-j] for j in range(1,t)))*inv(2*yy[0])%Q)
            one=[1]+[0]*(m-1)
            xx=([x,1]+[0]*m)[:m]
            basis=[one,xx,yy]
            while len(basis)<k:
                basis.append(mul(xx,basis[-2]))
            mat+=list(map(list,zip(*basis[:k])))
        return determinant(mat)*num*inv(den)%Q
    @lru_cache(None)
    def W(v):
        if max(map(abs,v))<=4:return leaf(v)
        b=tuple(x%2 for x in v)
        if not any(b):b=times(2,e)
        u=tuple((i+j)//2 for i,j in zip(v,b))
        w=diff(u,b)
        return (W(plus(u,e))*W(diff(u,e))*W(w)**2-W(plus(w,e))*W(diff(w,e))*W(u)**2)*inv(W(b))%Q
    return W


def lift(asymmetric):
    step = 1 if asymmetric else 2
    p=29
    Q=p*p
    def inv(v):return pow(v,-1,Q)
    # (1,3) has order 35 on y^2=x^3+x+7 mod 29.
    R=net([(1,3)],Q)
    def W(i):return R((i,))
    assert W(35)%p==0 and W(35)!=0
    def xy(a):
        x=(1-W(a+1)*W(a-1)*inv(W(a)**2))%Q
        y=W(2*a)*inv(2*W(a)**4)%Q
        assert (y*y-x*x*x-x-7)%Q==0
        return (x,y)
    cols=(1,7,37,178)
    U=net(list(map(xy,cols)),Q)
    def remap(w):
        r=prod(pow(W(t),2*x*x-x*sum(w),Q) for t,x in zip(cols,w))
        r*=prod(pow(W(cols[i]+cols[j]),w[i]*w[j],Q) for j in range(4) for i in range(j))
        return U(w)*r%Q
    places=((0,1,0,0),(-2,0,1,0),(-3,0,0,1))
    assert [dot(a,cols) for a in places]==[7,35,175]
    tt=(1,1,-2,1,2)
    delta=(1,1,4,2,2)
    assert dot(delta,tt)==0 and dot(delta,delta)==26
    @lru_cache(None)
    def make_label(d0,d1):
        X=times(step,plus(times(d0,places[0]),times(d1,places[1])))
        X1=times(step,plus(times(d0,places[1]),times(d1,places[2])))
        z=[times(t,places[0]) for t in tt]
        z[0]=plus(z[0],diff(times(5,X),X1))
        z[1]=plus(z[1],X1)
        assert tuple(dot(delta,r) for r in zip(*z))==times(5,X)
        assert dot(z[0],cols)==7 and dot(z[1],cols)==(1+5*step*(d0+5*d1))*7
        for w in z:
            assert remap(w)==W(dot(w,cols))
        return X,prod(remap(w) for w in z)%Q
    groups=0
    vals=[[0]*5 for _ in range(5)]
    for u,v,r,s in product(range(-2,3),repeat=4):
        norm=u*u+v*v+r*r+s*s
        factor={0:p,2:p+1,4:-1}.get(norm,0)
        if not factor:continue
        a,b=(u+2*v)%5,(r+2*s)%5
        X,m=make_label(u+2*v,(a-u-2*v)//5)
        Y,n=make_label(r+2*s,(b-r-2*s)//5)
        w=plus(diff(Y,X),places[0]) if asymmetric else tuple(q//2 for q in diff(Y,X))
        assert remap(w)==W(7*(b-a+int(asymmetric)))
        vals[a][b]+=factor*m*n*remap(w)
        groups+=1
    for a,b in product(range(5),repeat=2):
        assert vals[a][b]%p==0
        check=W(7*(b-a+int(asymmetric)))
        for j in (a,b):
            check*=prod(W(t*7+(35*step*j if i==1 else 0)) for i,t in enumerate(tt))
        assert vals[a][b]//p%p==check%p
    return groups,W(35),len(cols)

if __name__=='__main__':
    print('short chart',chart_test())
    print('zero tail',tails())
    print('coherent lift (raw groups, W_35 mod p², columns)',lift(False))
    print('asymmetric lift',lift(True))
