"""Small finite-field checks of fixed_kernel.md."""
from math import isqrt


def geo(x, v, p):
    return sum(pow(x,j,p) for j in range(v))%p


def main():
    identities=tests=0
    for p in (3,5,7,11,13):
        for v in range(1,p):
            m=p*v
            assert v<=isqrt(m)
            for x in range(1,p):
                assert (geo(x,m,p)-geo(x,v,p)+v*(x==1))%p==0
                identities+=1
        for g in range(1,p):
            t=next(h for h in range(1,p) if pow(g,h,p)==1)
            for v in range(1,t):
                c=[1]
                for j in range(v):
                    a=pow(g,j,p)
                    c=[(u-a*w)%p for u,w in zip([0]+c,c+[0])]
                assert all(c) and len(c)==v+1
                assert all(sum(w*geo(pow(g,e,p),b,p) for e,w in enumerate(c))%p==0
                           for b in range(1,v+1))
                tests+=1
    print("Frobenius",identities,"sharp kernels",tests,"PASS")


if __name__=="__main__":
    assert __debug__
    main()
