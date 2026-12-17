"""Legal v1 radix B=2^2+1, M=27. Verify the negative-order term over F_109."""
from math import prod
from check_trace_support import before, Ops, support

def run():
    p, M, B = 109, 27, 5
    delta = (5, 1, 1, 1, 1, 1, 5, 5, 5, 25)
    chart = (B,[2,0,1],[(0,1,0)]*3+[(1,0,0)]*3+[(5,0,0)])
    shift = (1,1,-49,1,1,1,1,1,1,1)
    assert sum(u*v for u,v in zip(delta,shift)) == 0
    assert sum(x*x for x in delta) == M*M+1
    neg = before(M,delta,-1)
    xi = tuple((1-x)//2 for x in delta)
    assert sorted(neg) == support(delta,M,-1,chart) == [(13,xi,-1,-1,-1),(14,xi,0,-1,1)]
    # Formal units c(1+t)^e, encoded by (c,e).
    rows = [(90,6),(87,0),(69,-46)]+[(2,1)]*7
    X = [(50,1),(6,0),(66,1)]
    for i, row in enumerate([(5,-1,0),(0,5,-1),(2,0,1)]):
        c = pow(2,shift[i],p)*prod(pow(a,w,p) for (a,e),w in zip(X,row))%p
        e = shift[i]+sum(e*w for (a,e),w in zip(X,row))
        assert (c,e)==rows[i]
    R = X[0]
    Z = pow(2,M,p)
    coeff = (1-Z)*(R[0]**14-R[0]**13*pow(Z,-1,p))*prod(pow(a,w,p) for (a,_),w in zip(rows,xi))%p
    all_terms = support(delta,M,0,chart)
    assert sorted(all_terms) == sorted(before(M,delta,0))
    ring = Ops(p,M,0)
    direct = ring.direct(delta,rows,R,2,0)
    assert ring.short(delta,rows,R,2,0,all_terms) == direct == {-1:4, 0:39}
    assert direct[-1] == coeff
    print('B=5, M=27, retained terms', len(all_terms), 'Laurent coefficients', direct)

if __name__=='__main__':
    run()
