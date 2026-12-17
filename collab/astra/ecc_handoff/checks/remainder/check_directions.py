"""Independent finite checks of the best-integer-step inequality in section 6."""
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Assertions required")

def bilinear(x,y,G):
    return sum(x[i]*y[j]*G[i][j] for i in range(2) for j in range(2))

def test(G):
    a,b=G[0]
    _,c=G[1]
    det=a*c-b*b
    assert det>0
    def norm(x): return bilinear(x,x,G)
    def radius(d):
        # det/trace is a lower bound on the smallest eigenvalue
        return isqrt(d*(a+c)//det)
    table=[]
    for eta in [(0,1),(1,0),(1,1)]:
        r=radius(norm(eta))
        candidates=[(norm(v),v) for v in product(range(-r,r+1),repeat=2)
                    if (v[0]%2,v[1]%2)==eta]
        v=min(candidates)[1]
        table.append(v)
    # Test rational translates using scaled integer coordinates.
    m=max(abs(t) for v in table for t in v)
    K=2*max(4,2*((2*m+1)*2).bit_length())
    longest=0
    ntests=0
    for den in (2,3,5,7):
        for x in product(range(-13,14),repeat=2):
            x0=tuple(t%den for t in x)
            rad=radius(norm(x0))
            closest=min(norm((i,j))
                        for i in range(-rad+(x0[0]+rad)%den,rad+1,den)
                        for j in range(-rad+(x0[1]+rad)%den,rad+1,den))
            nsteps=0
            y=x
            while norm(y)>closest:
                before=norm(y)-closest
                prev=y
                candidates=[]
                for v in table:
                    u=tuple(den*t for t in v)
                    t=(2*bilinear(y,u,G)+norm(u))//(2*norm(u))
                    z=tuple(yi-t*ui for yi,ui in zip(y,u))
                    candidates.append((norm(z),z))
                y=min(candidates)[1]
                nsteps+=1
                assert norm(y)<norm(prev)
                assert K*(norm(y)-closest)<=(K-1)*before
            assert norm(y)==closest
            longest=max(longest,nsteps)
            ntests+=1
    return ntests,longest

tests=[((1,0),(0,1)),((2,1),(1,2)),((5,-4),(-4,5)),
       ((1,3),(3,10)),((7,5),(5,4)),((10,1),(1,3))]
if __name__=="__main__":
    results=[test(G) for G in tests]
    print("closest point checks:",sum(n for n,_ in results),
          "longest test path:",max(l for _,l in results))

