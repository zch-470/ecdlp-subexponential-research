"""Enumerate surviving raw Fourier terms first, independently of the thin bound."""
from check_huge_trace import support,tri,sg,Ops
from check_trace_shear import build


def before(M,D,K):
    # For each torsion sector b the original exponent is
    # 2 M E = 2 sum (M T_l + b D_i l)
    #         + M(nu^2+b^2) - b sum D + (M nu+b)(2k+1).
    out=[]
    for b in range(M):
        centers=[-(b*d//M) for d in D]
        floors=[M*tri(l)+b*d*l for l,d in zip(centers,D)]
        ell=[0]*len(D)
        def rec(i,left):
            if i<len(D):
                for step in (1,-1):
                    u=centers[i] if step>0 else centers[i]-1
                    while True:
                        excess=2*(M*tri(u)+b*D[i]*u-floors[i])
                        assert excess>=0
                        if excess>left: break
                        ell[i]=u
                        rec(i+1,left-excess)
                        u+=step
                return
            # Start at the first root-surviving k on the appropriate side.
            q=sum((2*l-1)*d for l,d in zip(ell,D))
            k=((M-1-q)//2)%M
            if nu<0:k-=M
            while abs(r)*abs(2*k+1)-abs(r)<=left:
                w02=(q+2*k+1)//M
                assert q+2*k+1==M*w02 and w02&1
                E2=2*sum(tri(l) for l in ell)+nu*nu+nu*(2*k+1)+b*b+b*w02
                assert not E2%2 and E2//2<=K
                xi=tuple(l-d*nu for l,d in zip(ell,D))
                sign=sg(sum(ell)+nu+b)*(1 if nu>=0 else -1)
                out.append((r,xi,(w02-1)//2+b,E2//2,sign))
                if not r:break
                k+=M if nu>=0 else -M
        for step in (1,-1):
            nu=0 if step>0 else -1
            while True:
                r=M*nu+b
                bound=2*M*K-2*sum(floors)-M*(nu*nu+b*b)+b*sum(D)-abs(r)
                if bound<0:break
                rec(0,bound)
                nu+=step
    return out


def run():
    # Include chart data literally produced by the stated digitwise squares.
    d11=(3,1,1,1,1,1,3,3,3,9)
    chart=(3,[2,0,1],[(0,1,0)]*3+[(1,0,0)]*3+[(3,0,0)])
    n=total=0
    for M,D,K in [(3,(1,3),8),(3,(1,)*10,0),(5,(1,1,2,1,1,3,3),2),
                  (7,(1,-7),14),(9,(1,0,9),15),(11,d11,-1),(11,d11,0),
                  (13,(1,5,12),5),(15,(5,1,1,9,9,6,1),2),(21,(1,21),22),
                  (25,(1,15,20),8),(33,(1,-33),8)]:
        current=support(D,M,K,chart if M==11 else None)
        earlier=before(M,D,K)
        assert sorted(current)==sorted(earlier)
        assert len(set(current))==len(current)
        if M==11 and K<0:
            assert current==[(5,tuple((1-d)//2 for d in D),-1,-1,-1),
                            (6,tuple((1-d)//2 for d in D),0,-1,1)]
        n+=1;total+=len(current)
        print(M,K,len(current))
    ring=Ops(23,11,0)
    j,k,t,T=build(ring,d11,chart,(2,1),0)
    assert ring.direct(d11,j[0],j[1],5,0)=={0:14,-1:19}
    print('paired-support multiset comparisons',n,'total terms',total)


if __name__=='__main__':run()
