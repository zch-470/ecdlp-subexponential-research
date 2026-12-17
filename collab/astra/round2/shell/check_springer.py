"""Toy exact arithmetic for springer.md, Python 3.10+ standard library.

Odd-rank tests use test-only conic points under polynomial rotations.
Even-rank tests construct the extension certificate using only the generators
2 and 3 when they suffice in the small examples below.
"""

from collections import Counter
from math import gcd, isqrt
from functools import cache


def clean(a):
    while a and not a[-1]:
        a.pop()
    return a


def add(a,b,m,sign=1):
    c = a[:] + [0]*max(0,len(b)-len(a))
    for j,x in enumerate(b):
        c[j]=(c[j]+sign*x)%m
    return clean(c)


def scale(a,c,m):
    return clean([x*c%m for x in a])


def mul(a,b,m):
    c = [0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]=(c[i+j]+x*y)%m
    return clean(c)


def divrem(a,b,m):
    assert b and b[-1]==1
    r = a[:]
    q = [0]*max(0,len(a)-len(b)+1)
    while len(r)>=len(b):
        i = len(r)-len(b)
        q[i] = t = r[-1]
        for j,x in enumerate(b):
            r[i+j]=(r[i+j]-t*x)%m
        clean(r)
    assert add(mul(q,b,m),r,m)==a
    return q,r


def pn(c,m):
    out = []
    for v in c:
        out=add(out,mul(v,v,m),m)
    return out


def ev(c,x,m):
    y=0
    for a in reversed(c):
        y=(y*x+a)%m
    return y


def norm(v,m):
    return sum(x*x for x in v)%m


class Done(Exception):
    pass


def unit(s,m):
    g=gcd(s,m)
    if 1<g<m:
        raise Done("split",g)
    assert g==1
    return s


def negative(v,m):
    assert norm(v,m)==0 and any(v)
    j = next(i for i,x in enumerate(v) if x)
    inv = pow(unit(v[j],m),-1,m)
    sol = [x*inv%m for i,x in enumerate(v) if i!=j]
    assert norm(sol,m)==m-1
    raise Done("negative",sol)


def trans(a):
    return [list(i) for i in zip(*a)]


def prodmat(a,b,m):
    return [[sum(x*y for x,y in zip(r,s))%m for s in trans(b)] for r in a]


def similarity(v,m):
    n=len(v)
    if n==1:
        return [[v[0]]]
    h=n//2
    x,y = v[:h],v[h:]
    a,b = norm(x,m),norm(y,m)
    if not a or not b:
        w=similarity(x if a else y,m) if a or b else [[0]*h for _ in range(h)]
        z=[0]*h
        return [r+z for r in w]+[z+r for r in w]
    unit(a,m)
    ib=pow(unit(b,m),-1,m)
    A,B=similarity(x,m),similarity(y,m)
    invB=[[t*ib%m for t in r] for r in trans(B)]
    D=trans(prodmat(prodmat(invB,A,m),B,m))
    return [r+s for r,s in zip(A,B)] + [[-x%m for x in r]+s for r,s in zip(trans(B),D)]


def compose(v,w,m):
    a=similarity(v,m)
    out=[sum(x*y for x,y in zip(r,w))%m for r in a]
    assert norm(out,m)==norm(v,m)*norm(w,m)%m
    return out


def descend(f,c,m,x=None):
    """Stream the degree descent. A test counter records the chain length."""
    size=1 << (len(c)-1).bit_length()
    product=[1]+[0]*(size-1)
    initial=f[:]
    steps=0
    try:
        while len(f)>1:
            assert f[-1]==1 and c[0]==[1]
            d=len(f)-1
            e=max(map(len,c))-1
            assert 0<=e<d
            z=pn(c,m)
            q,r=divrem(z,f,m)
            assert r==[]
            leading=[v[e] if len(v)>e else 0 for v in c]
            a=norm(leading,m)
            if not a:
                negative(leading,m)
            unit(a,m)
            g=scale(q,pow(a,-1,m),m)
            assert g[-1]==1 and len(g)-1==2*e-d<d
            assert (len(g)-len(f))%2==0
            if x is not None:
                vec=[ev(v,x,m) for v in c]
                val=ev(f,x,m)
                if val==0:
                    negative(vec,m)
                unit(val,m)
                next_val=ev(g,x,m)
                # A nonunit next value can be handled by the very same identity.
                if next_val==0:
                    negative(vec,m)
                unit(next_val,m)
                assert norm(vec,m)==a*val*next_val%m
                for j,v in enumerate((vec,leading)):
                    w=v+[0]*(size-len(v))
                    if (steps+j)%2:
                        inv=pow(unit(norm(w,m),m),-1,m)
                        w=[i*inv%m for i in w]
                    product=compose(w,product,m)
            steps+=1
            f=g
            if len(f)>1:
                c=[divrem(v,f,m)[1] for v in c]
        assert len(initial)%2==1 and x is not None and f==[1]
        assert norm(product,m)==ev(initial,x,m)
        return "value",product,steps
    except Done as stop:
        kind,w=stop.args
        if kind=="split":
            assert 1<w<m and m%w==0
        else:
            assert kind=="negative" and norm(w,m)==m-1
        return kind,w,steps


def odd_tests():
    count=Counter()
    for m in range(3,160,2):
        x,y=next((x,y) for x in range(m) for y in range(m) if (x*x+y*y+1)%m==0)
        for d in (1,3,5,7,9,11):
            f=[m-1]+[0]*(d-1)+[1]
            def reduce(p):
                return divrem(p,f,m)[1]
            inv=reduce([pow(2,-1,m)*(-1)**(j//2)%m if not j%2 else 0 for j in range(2*d-1)])
            assert reduce(mul(inv,[1,0,1],m))==[1]
            a=reduce(mul(inv,[1,0,m-1],m))
            b=reduce(mul(inv,[0,2],m))
            c=[[1],add(scale(a,x,m),scale(b,y,m),m,-1),
               add(scale(a,y,m),scale(b,x,m),m)]
            kind,_,steps=descend(f,c,m)
            assert kind!="value"
            count[kind]+=1
            count["nonconstant"]+=steps>0
    print("odd monic quotients",dict(count))


@cache
def words(l):
    w={1:()}
    while True:
        for h in w:
            if (-1-h)%l in w:
                return w[h],w[(-1-h)%l]
        old=len(w)
        for x,v in list(w.items()):
            for b in (2,3):
                if b%l:
                    w.setdefault(x*b%l,v+(b,))
        if len(w)==old:
            return None


def certificate(l,m):
    f=[1]*l
    def pm(x,y):
        return divrem(mul(x,y,m),f,m)[1]
    def tp(i):
        return divrem([0]*(i%l)+[1],f,m)[1]
    def quat(x,y):
        d=[]
        for js in ((1,-2,-3,-4),(2,1,4,-3),(3,-4,1,2),(4,3,-2,1)):
            z=[]
            for a,j in zip(x,js):
                z=add(z,pm(a,y[abs(j)-1]),m,1 if j>0 else -1)
            d.append(z)
        return d
    def label(word):
        q=([1],[],[],[])
        j=1
        for b in word:
            if b==2:
                vec=([1],tp(j*((l+1)//2)),[],[])
            else:
                v=scale(tp(j),pow(2,-1,m),m)
                vec=(add([1],v,m),v,v,v)
            q=quat(q,vec)
            j=j*b%l
        assert divrem(pn(q,m),f,m)[1]==[1]*j and 0<j<l
        return q,j
    wa,wb=words(l)
    a,h=label(wa)
    b,k=label(wb)
    assert (h+k+1)%l==0
    c=[[1]]+[pm(x,tp((l+1)//2)) for x in a]+[pm(x,tp((h+1)*((l+1)//2))) for x in b]
    assert divrem(pn(c,m),f,m)[1]==[]
    return f,c


def even_tests():
    count=Counter()
    for l in (3,5,7,11,13,17,19,23,29,31,37,41):
        assert words(l)
        for m in (3,5,7,9,11,13,15,17,25,27,35,49,65,77,101):
            f,c=certificate(l,m)
            count["ramified"]+=m%l==0
            for x in {0,1,2,3,m-1}:
                kind,w,steps=descend(f,c,m,x)
                count[kind]+=1
                count["max_steps"]=max(count["max_steps"],steps)
                if kind=="value":
                    assert len(w)==16 and norm(w,m)==sum(pow(x,i,m) for i in range(l))%m
    print("cyclotomic polynomial descent",dict(count))


def geometric_digits():
    count=mixed=0
    for m in range(3,97,2):
        for u in range(2,m):
            if gcd(u-1,m)>1:
                continue
            s=next((s for s in range(3,m,2) if pow(u,s,m)==1),None)
            if not s:
                continue
            for k in (s,3*s):
                for y in (2,3,5,8,11):
                    n=k-1
                    p=1
                    subtotal=0
                    total=0
                    while n:
                        d=n%y
                        a=d*p
                        total+=pow(u,subtotal+1,m)*sum(pow(u,j,m) for j in range(a))
                        subtotal+=a
                        n//=y
                        p*=y
                    assert subtotal==k-1 and total%m==m-1
                    count+=1
            divs=[p for p in range(3,m+1,2) if m%p==0 and
                  all(p%k!=0 for k in range(2,isqrt(p)+1))]
            local=[next(j for j in range(1,s+1) if pow(u,j,p)==1) for p in divs]
            mixed+=len(set(local))>1
    print("odd multiples and radix identities",count,"different local orders",mixed)


if __name__=="__main__":
    assert __debug__
    odd_tests()
    even_tests()
    geometric_digits()
    print("PASS")

